"""Dependency-free Python interface to the shared high-performance C++ engine."""
from __future__ import annotations
import ctypes as ct
from functools import lru_cache
from pathlib import Path
import math
import os

ROOT = Path(__file__).resolve().parents[1]
BASES = ('aug-cc-pVDZ','aug-cc-pVTZ','aug-cc-pVQZ','aug-cc-pV5Z')
TAGS = ('avdz','avtz','avqz','av5z')
METHODS = {'mp2':'MP2','ccsd':'CCSD','t':'(T)','(t)':'(T)','ccsd(t)':'CCSD(T)','ccsd_t':'CCSD(T)'}
FILES = {'MP2':'mp2','CCSD':'ccsd','(T)':'t','CCSD(T)':'ccsd_t'}
KCAL = 627.5095

def read_xyz(path: str | Path) -> list[float]:
    """Read a single XYZ frame in Angstrom, with consecutive O H H waters."""
    lines=Path(path).read_text().splitlines()
    if len(lines)<2: raise ValueError('XYZ needs an atom count and a comment line')
    try: n=int(lines[0])
    except ValueError as e: raise ValueError('Invalid XYZ atom count') from e
    if n<=0 or n%3 or n>3000000: raise ValueError('Atom count must be a positive multiple of 3 (maximum 3000000)')
    if len(lines)<n+2 or any(s.strip() for s in lines[n+2:]): raise ValueError('Expected exactly one complete XYZ frame')
    xyz=[]
    for i,line in enumerate(lines[2:n+2]):
        fields=line.split()
        if len(fields)!=4 or fields[0]!=('O' if i%3==0 else 'H'):
            raise ValueError(f'Atom {i+1}: expected element x y z in consecutive O H H order')
        v=[float(x) for x in fields[1:]]
        if not all(math.isfinite(x) for x in v):raise ValueError('Nonfinite coordinate')
        xyz.extend(v)
    return xyz

@lru_cache(maxsize=1)
def _engine():
    folder=Path(os.environ.get('WATERCORR_BUILD',ROOT/'build'))
    candidates=[folder/name for name in ('libwatercorr.so','libwatercorr.dylib','watercorr.dll')]
    candidates += [folder/'Release'/'watercorr.dll']
    path=next((p for p in candidates if p.is_file()),None)
    if path is None:raise RuntimeError('Build the engine first: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --config Release -j')
    try:
        lib=ct.CDLL(str(path))
    except OSError as e:
        raise RuntimeError('Cannot load native engine. Python and the compiled library must use the same CPU architecture. On Apple Silicon use native ARM Python, or rebuild for your Python architecture. Details: '+str(e)) from e
    lib.watercorr_evaluate.argtypes=[ct.POINTER(ct.c_char_p),ct.c_int,ct.POINTER(ct.c_double),ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_char_p,ct.c_int]
    lib.watercorr_evaluate.restype=ct.c_int
    return lib

def extrapolate(low: float, high: float, x: int, y: int) -> float:
    """Two-point inverse-cubic correlation CBS; inputs and output share units."""
    if not 0<x<y or not all(math.isfinite(e) for e in (low,high)):
        raise ValueError('Require finite energies and 0 < X < Y')
    return (y**3*high-x**3*low)/(y**3-x**3)

def predict(xyz: str | Path, method: str | None=None, basis: str | None=None,
            *, cbs: bool=False, threads: int=1, models: str | Path | None=None,
            atm: bool=False, cbs_cc_q5: bool=False,
            five_xyz: str | Path | None=None) -> list[dict]:
    """Predict correlation binding contributions (1B, 2B, total), in kcal/mol.

    With no selection: MP2 D/T/Q/5 and CCSD(T) D/T/Q.
    CBS adds MP2 Q/5 and/or CCSD(T) T/Q estimates on this same geometry.
    Isolated clusters. Pair contributions vanish for R_OO > 15 Angstrom.
    Optional ATM is returned separately; total remains 1B+2B. Q response is
    reused at 5Z and held fixed for CBS. MP2+ATM is a diagnostic, not MP2.
    cbs_cc_q5 adds the paper's CCSD(T) Q/estimated-5 correlation limit,
    with canonical optimized monomer references. Optional five_xyz supplies
    its 5Z geometry; otherwise both use xyz. Not a full total-energy CBS.
    """
    if not isinstance(threads,int) or isinstance(threads,bool) or threads<1:raise ValueError('threads must be a positive integer')
    try: methods=[METHODS[method.lower()]] if method else ['MP2','CCSD(T)']
    except KeyError as e:raise ValueError('Choose MP2, CCSD, (T), or CCSD(T)') from e
    if cbs_cc_q5 and cbs:raise ValueError('Choose --cbs or --cbs-cc-q5, not both')
    if cbs_cc_q5 and 'CCSD(T)' not in methods:raise ValueError('--cbs-cc-q5 requires CCSD(T) among the selected methods')
    if five_xyz is not None and not cbs_cc_q5:raise ValueError('--five-xyz requires --cbs-cc-q5')
    if atm and any(m not in ('MP2','CCSD(T)') for m in methods):
        raise ValueError('ATM is available with MP2 (diagnostic) or CCSD(T), not separate CCSD or (T) components')
    aliases={name.lower():i for i,name in enumerate(BASES)}
    aliases.update({name:i for i,name in enumerate(TAGS)})
    aliases.update({name:i for i,name in enumerate(('d','t','q','5'))})
    try: selected=aliases[basis.lower()] if basis else None
    except KeyError as e:raise ValueError('Choose aug-cc-pVDZ, aug-cc-pVTZ, aug-cc-pVQZ, or aug-cc-pV5Z') from e
    requested=[];all_keys=[]
    for m in methods:
        count=4 if m=='MP2' else 3
        if selected is not None and selected>=count:raise ValueError(f'{m}/{basis} is unavailable')
        requested.extend((m,b) for b in range(count) if selected is None or b==selected)
    all_keys=list(requested)
    if cbs:
        for m in methods:
            if m not in ('MP2','CCSD(T)'):raise ValueError('CBS supports MP2 Q/5 and CCSD(T) T/Q')
            for b in ((2,3) if m=='MP2' else (1,2)):
                if (m,b) not in all_keys:all_keys.append((m,b))
    directory=Path(models) if models else ROOT/'models'
    paths=[str((directory/f'{FILES[m]}_{TAGS[b]}.bin').resolve()).encode() for m,b in all_keys]
    coords=read_xyz(xyz)
    data=(ct.c_double*len(coords))(*coords);output=(ct.c_double*(2*len(paths)))()
    error=ct.create_string_buffer(2048)
    status=_engine().watercorr_evaluate((ct.c_char_p*len(paths))(*paths),len(paths),data,len(coords)//3,threads,output,error,len(error))
    if status:raise ValueError(error.value.decode())
    energies={key:(output[2*i]*KCAL,output[2*i+1]*KCAL) for i,key in enumerate(all_keys)}
    def row(m,b,values):return dict(method=m,basis=b,one_body=values[0],two_body=values[1],total=sum(values))
    result=[row(m,BASES[b],energies[m,b]) for m,b in requested]
    if cbs:
        for m in methods:
            x,y=(4,5) if m=='MP2' else (3,4)
            low,high=energies[m,x-2],energies[m,y-2]
            result.append(row(m,'CBS(Q/5)' if m=='MP2' else 'CBS(T/Q)',tuple(extrapolate(low[k],high[k],x,y) for k in range(2))))
    if cbs_cc_q5:
        coords5=read_xyz(five_xyz) if five_xyz is not None else coords
        if len(coords5)!=len(coords):raise ValueError('Q and 5 geometries must contain the same number of waters')
        data5=(ct.c_double*len(coords5))(*coords5)
        lib=_engine()
        lib.watercorr_cbs_cc_q5.argtypes=[ct.c_char_p,ct.POINTER(ct.c_double),ct.POINTER(ct.c_double),ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_char_p,ct.c_int]
        lib.watercorr_cbs_cc_q5.restype=ct.c_int
        values=(ct.c_double*16)()
        status=lib.watercorr_cbs_cc_q5(str(directory.resolve()).encode(),data,data5,len(coords)//3,threads,values,error,len(error))
        if status:raise ValueError(error.value.decode())
        names=('cluster_Q_Eh','cluster_5_estimated_Eh','cluster_CBS_Eh',
               'monomer_Q_Eh','monomer_5_Eh','monomer_CBS_Eh',
               'cc_binding_Q_on_5_geometry_Eh','mp2_binding_Q_on_5_geometry_Eh',
               'mp2_binding_5_on_5_geometry_Eh','cc_binding_5_estimated_Eh',
               'native_cc_Q_reference_Eh','native_mp2_Q_reference_Eh','native_mp2_5_reference_Eh')
        result.append(dict(method='CCSD(T)',basis='CBS(Q/5-estimated)',
                           one_body=values[0]*627.5094740631,two_body=values[1]*627.5094740631,
                           total=values[2]*627.5094740631,estimated=True,
                           same_geometry=coords5==coords,
                           correlation_details=dict(zip(names,values[3:]))))
    if atm:
        lib=_engine()
        lib.watercorr_atm.argtypes=[ct.c_char_p,ct.POINTER(ct.c_double),ct.c_int,ct.c_int,ct.POINTER(ct.c_double),ct.c_char_p,ct.c_int]
        lib.watercorr_atm.restype=ct.c_int
        cache={}
        for r in result:
            b=2 if r['basis'].startswith('CBS') else min(BASES.index(r['basis']),2)
            if b not in cache:
                value=ct.c_double()
                path=str((directory/'atm'/f'{TAGS[b]}.dat').resolve()).encode()
                status=lib.watercorr_atm(path,data,len(coords)//3,threads,ct.byref(value),error,len(error))
                if status:raise ValueError(error.value.decode())
                cache[b]=value.value*627.5094740631
            r.update(atm=cache[b],atm_basis=BASES[b],total_with_atm=r['total']+cache[b])
    return result
