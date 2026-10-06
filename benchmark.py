"""Reproducible warm-cache benchmark; numerical models are unchanged."""
import json
import platform
import statistics
import time
from watercorr import predict
from watercorr.api import ROOT, _engine

def measure(call, count=30):
    call()
    times=[]
    for _ in range(count):
        start=time.perf_counter();call();times.append(time.perf_counter()-start)
    return 1000*statistics.median(times)

if __name__=='__main__':
    xyz=ROOT/'examples/cluster_102.xyz'
    keys=[('MP2',b) for b in ('D','T','Q','5')]+[('CCSD(T)',b) for b in ('D','T','Q')]
    print(json.dumps(dict(platform=platform.system(),architecture=platform.machine(),
        openmp=bool(_engine().watercorr_has_openmp()),waters=102,pairs=5151,repetitions=30,
        warm_cache_median_ms={
            'seven_models_separate_calls_1_thread':measure(lambda:[predict(xyz,m,b) for m,b in keys]),
            'seven_models_batched_1_thread':measure(lambda:predict(xyz)),
            'seven_models_batched_4_threads':measure(lambda:predict(xyz,threads=4)),
            'single_MP2_aVTZ_1_thread':measure(lambda:predict(xyz,'MP2','T'))}),indent=2))
