"""Run a clean-room check with just the two published Zenodo archives.

Requires Python 3.11, numpy, scipy and threadpoolctl. The default inspects the
weight inventory. --refit also re-trains the 216 nominal challenge networks,
runs both equation searches, refits the two Gaia aggregate studies and repeats
the tidal coefficient audit. Exact equality is an environment-specific test.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from hashlib import file_digest
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

FILES = {
    'I': '183b53d061ec388b98f205c36e40bfb97681898b046c1b72bd8519d77a946997',
    'II': '8b52169c2e7800197b7c2a205e9626e07a0e792a89df4dcd36179b487a8995d2',
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def records(path):
    return json.loads(path.read_bytes())


def run(path, *args):
    subprocess.run([sys.executable, '-B', path.name, *args], cwd=path.parent, check=True)


def extract(archives, scratch):
    for paper, expected in FILES.items():
        stem = f'Nathalia_Stellar_{paper}_S117_Supplement_David_Cartagena'
        with (archives/(stem+'.zip')).open('rb') as f:
            require(file_digest(f,'sha256').hexdigest() == expected, f'Unrecognized ZIP for {paper}')
            f.seek(0)
            with ZipFile(f) as z:
                z.extractall(scratch)
        (scratch/stem).rename(scratch/paper)


def inventory(root):
    for paper in FILES:
        run(root/paper/'verify.py')
    field = root/'I/field'
    models = {}
    blocks = sorted((field/'runs').glob('*_ann.json'))
    for block in blocks:
        obj = records(block)
        for row in obj['rows']:
            k = (obj['condition'], row['field'])
            require(k not in models, 'Repeated network')
            w = row['weights']
            require(len(w)==321 and all(map(math.isfinite,w)), 'Invalid weights')
            models[k] = row['selected']
    conditions = records(field/'plan.json')['conditions']
    require(set(models) == {(c,i) for c in conditions for i in range(288)}, 'Missing network')
    require(len(blocks)==80 and len(models)==2880, 'Inventory size')
    print(len(blocks),'files,',len(models),'networks,',321*len(models),'selected parameter values.')
    with (field/'equations.jsonl').open() as f:
        require(sum(1 for r in f if json.loads(r)['coeff'])==8928, 'Missing equations')
    require(len(records(root/'I/motivation/equations.json')['rows'])==70,'Pilot inventory')
    with (root/'II/bridge/forces.csv').open() as f:
        rows=list(csv.DictReader(f))
        require(len(rows)==1152 and all(math.isfinite(float(r[k])) for r in rows for k in ('A','h','B')), 'Historical forces')
    print('8,928 selected formulas including controls. 70 pilot records. 1,152 stored force inputs.')


def train_block(args):
    path, j = args
    sys.path.insert(0,str(path))
    import study
    return study.train(('noise',j,study.register()))


def refit(root, jobs):
    # No weight, forecast or score files in the fresh fitting folder.
    ref=root/'I/field'
    fresh=root/'refit'
    fresh.mkdir()
    for p in ref.glob('*.py'):
        shutil.copyfile(p,fresh/p.name)
    sys.path.insert(0,str(fresh))
    import numpy as np
    import ann, fields, find, score, study
    study.register()
    with ProcessPoolExecutor(jobs) as pool:
        list(pool.map(train_block,[(fresh,j) for j in range(2,8)]))
    new=[]
    for j in range(2,8):
        nets=records(fresh/'runs'/f'noise_{j}_ann.json')['rows']
        obs=[fields.observations(i,'noise') for i in range(36*j,36*j+36)]
        queries=[[(z,*ann.jets(np.asarray(net['weights']),z)) for z,_,_ in data]
                 for net,data in zip(nets,obs,strict=True)]
        direct=find.solve(find.inputs(obs),j)
        extracted=find.solve(find.inputs(queries),j)
        new.extend(zip(nets,direct,extracted,strict=True))
    # Only now read the archived parameters and scores.
    original={r['field']:r for j in range(2,8)
              for r in records(ref/'runs'/f'noise_{j}_ann.json')['rows']}
    formulas={(r['field'],r['method']):r for r in map(json.loads,(ref/'equations.jsonl').read_text().splitlines())
              if r['condition']=='noise'}
    with (ref/'scores.csv').open() as f:
        saved={(int(r['field']),r['method']):r for r in csv.DictReader(f) if r['condition']=='noise'}
    same=[0,0,0]
    results=[]
    maximum=0.
    z=score.Z
    for net,direct,extracted in new:
        i=net['field']
        same[0]+=int(all(net[k]==original[i][k] for k in ('weights','selected')))
        truth=fields.truth(i,z)[0]
        pred=[ann.jets(np.asarray(net['weights']),z)[0]]
        for j,(key,r) in enumerate([('direct',direct),('distilled',extracted)],1):
            old=formulas[i,key]
            same[j]+=int(all(json.loads(json.dumps(r[k]))==old[k] for k in ('coeff','ops','heights')))
            pred.append(find.estimate(r,z)[0])
        result=[]
        for method,y in zip(('network','direct','distilled'),pred,strict=True):
            values=[]
            for b in ('e_out','far','last'):
                mask=score.BANDS[b]
                v=score.rel(y[mask],truth[mask])
                maximum=max(maximum,abs(v-float(saved[i,method][b])))
                values.append(v)
            result.append(values)
        results.append(result)
    s=np.asarray(results)
    print('Exact matches for weights, direct and extracted:',same)
    print('Maximum absolute discrepancy in exterior scores:',maximum)
    print('Median percentage errors by band (network, direct, extracted):',np.median(s,axis=0))
    print('Wins per band, direct and extracted:',(s[:,1:]<s[:,0:1]).sum(axis=0))
    print('Geometric ratio:',np.exp(np.mean(np.log(s[:,2,0]/s[:,1,0]))))
    require(same==[216,216,216] and maximum<1e-9,'Environment differs from the reference run')
    for name, scripts in [('gaia',['study.py','design.py','verify.py']),('observed',['kinematics.py','plan.py'])]:
        a,b=root/'I'/name,root/name
        b.mkdir()
        for file in scripts+['train_counts.csv','validation_counts.csv']:
            shutil.copyfile(a/file,b/file)
        run(b/scripts[0],'replay')
        for f in ('fits.json','scores.csv'):
            require((a/f).read_bytes()==(b/f).read_bytes(),name+'/'+f+' differs')
        print(name,'refit and scores identical using only the supplied aggregate counts')
    run(root/'II/recovery/replay.py','replay')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives',type=Path,help='Folder containing the two original S117 ZIPs')
    parser.add_argument('--refit',action='store_true')
    parser.add_argument('--jobs',type=int,choices=range(1,7),default=4)
    opts=parser.parse_args()
    if not __debug__:raise RuntimeError('Enable assertions')
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
        os.environ[key]='1'
    os.environ.pop('PYTHONPATH',None)
    os.environ['PYTHONNOUSERSITE']='1'
    with TemporaryDirectory() as folder:
        path=Path(folder)
        extract(opts.archives,path)
        inventory(path)
        if opts.refit:
            refit(path,opts.jobs)
    print('PASS')
