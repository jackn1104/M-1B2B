import argparse
import json
from .api import predict

def main():
    p=argparse.ArgumentParser(description='M-1B2B: water correlation binding contribution, Delta E_corr_M-1B2B (kcal/mol). Not total binding energy.')
    p.add_argument('xyz',help='One XYZ frame, Angstrom, consecutive O H H waters')
    p.add_argument('--method',help='MP2, CCSD, (T), or CCSD(T); default MP2 and CCSD(T)')
    p.add_argument('--basis',help='Full aug-cc-pVXZ name; default all available for the selected method')
    p.add_argument('--cbs',action='store_true',help='Add MP2 Q/5 and/or CCSD(T) T/Q inverse-cubic CBS')
    p.add_argument('--cbs-cc-q5',action='store_true',help="Add paper CCSD(T) Q/estimated-5 correlation CBS with canonical optimized monomer references; separate from --cbs")
    p.add_argument('--five-xyz',help='Optional 5Z geometry for --cbs-cc-q5; default: supplied XYZ used at both Q and 5')
    p.add_argument('--atm',action='store_true',help='Report optional basis-specific ATM and 1B+2B+ATM; Q ATM held fixed for CBS; MP2+ATM is diagnostic')
    p.add_argument('--threads',type=int,default=1)
    p.add_argument('--models',help='Alternative model directory')
    p.add_argument('--json',action='store_true')
    a=p.parse_args()
    try: rows=predict(a.xyz,a.method,a.basis,cbs=a.cbs,threads=a.threads,models=a.models,atm=a.atm,cbs_cc_q5=a.cbs_cc_q5,five_xyz=a.five_xyz)
    except (ValueError,RuntimeError,OSError) as e:p.exit(1,f'Error: {e}\n')
    if a.json:print(json.dumps(dict(units='kcal/mol',quantity='correlation binding contribution, 1B+2B',results=rows),indent=2))
    else:
        print('Correlation binding contribution: Delta E_corr_M-1B2B [kcal/mol]')
        print(f'{"Method":12}{"Basis":24}{"1B":>16}{"2B":>16}{"1B+2B":>16}')
        for r in rows:print(f'{r["method"]:12}{r["basis"]:24}{r["one_body"]:16.6f}{r["two_body"]:16.6f}{r["total"]:16.6f}')
        if a.atm:
            print('\nOptional ATM [kcal/mol]; total above remains 1B+2B. MP2+ATM is diagnostic.')
            print(f'{"Method":12}{"Basis":24}{"ATM basis":18}{"ATM":>16}{"1B+2B+ATM":>16}')
            for r in rows:print(f'{r["method"]:12}{r["basis"]:24}{r["atm_basis"]:18}{r["atm"]:16.6f}{r["total_with_atm"]:16.6f}')

if __name__=='__main__':main()
