"""Independent coordinate and analytic-expectation checks, including fresh random draws."""
import csv,json,itertools,math
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
atlas=json.load(open('data/atlas.json'))
refs={};eligible={'Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'}
for g in atlas['genes'].values():
    for source,model in g['models'].items():
        coords={p[0]:p[1:4] for p in model['points'] if source=='pdb' or p[4]>=70}
        sites={p[4] for p in g['variants']} & set(coords)
        selected={p[4] for p in g['variants'] if p[6] in eligible} & sites
        ids=sorted(sites)
        if len(ids)<2:continue
        pos=np.array(ids)
        points=np.array([coords[i] for i in ids])
        edges=cKDTree(points).query_pairs(8.0,output_type='ndarray')
        edges=edges[np.abs(pos[edges[:,0]]-pos[edges[:,1]])>2]
        include=np.isin(pos,sorted(selected))
        e=edges[include[edges].all(axis=1)]
        mat=coo_matrix((np.ones(len(e)),(e[:,0],e[:,1])),shape=(len(pos),len(pos)))
        _,labels=connected_components(mat,directed=False)
        sizes=sorted((int(x) for x in np.bincount(labels) if x>1),reverse=True)
        k,n=len(selected),len(ids)
        expected=len(edges)*k*(k-1)/(n*(n-1))
        ans={'mapped_distinct':k,'observed_distinct':n,'close_pairs':len(e),'sizes':sizes,'possible_close_pairs':len(edges),'analytic_mean':expected}
        refs[g['gene']+'_'+source]=ans
        if g['gene']=='MEN1' and source=='pdb':
            rng=np.random.default_rng(27182)
            counts=[]
            for _ in range(19999):
                sel=np.zeros(n,dtype=bool)
                sel[rng.choice(n,k,replace=False)]=True
                counts.append(int(np.count_nonzero(sel[edges[:,0]] & sel[edges[:,1]])))
            ans.update(independent_seed=27182,independent_draws=len(counts),simulated_mean=float(np.mean(counts)),exceed=sum(x>=len(e) for x in counts))
            assert abs(ans['simulated_mean']-expected)<0.4
            assert (k,n,len(e),sizes)==(90,467,113,[50,23,4,2,2])
            print('MEN1',ans)
Path('tests/independent.json').write_text(json.dumps(refs,indent=2)+'\n')
print('PASS',len(refs),'gene-structure combinations')
