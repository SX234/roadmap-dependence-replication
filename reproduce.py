"""Recalculate the paper's inventory and distance comparisons. No network access."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
if not __debug__:
    sys.exit("Use standard Python without optimization flags.")
for line in (root/'SHA256SUMS').read_text().splitlines():
    digest, name = line.split('  ',1)
    if hashlib.sha256((root/name).read_bytes()).hexdigest() != digest:
        sys.exit('Checksum mismatch: '+name)
out = Path(sys.argv[1]) if len(sys.argv)>1 else Path('results')
out.mkdir(exist_ok=False)
def read(name):
    return pd.read_csv(root/'data'/(name+'.csv'))
def save(df,name):
    df.to_csv(out/(name+'.csv'),index=False)

t = read('tiles')
main = t.query('threshold==8 and budget==0.2').sort_values(['area','tile']).set_index('tile')
order = main.index
assert len(order)==374 and order.is_unique
sizes = main.groupby('area').size()
assert sizes.to_dict()=={'Khartoum':44,'Paris':40,'Shanghai':148,'Vegas':142}
rng = np.random.Generator(np.random.PCG64(2026110701))
offset = 0
blocks = []
for size in sizes:
    blocks.append(rng.integers(offset,offset+size,size=(10000,size),dtype=np.int64))
    offset += size
idx = np.hstack(blocks)
assert hashlib.sha256(idx.astype('<i8').tobytes()).hexdigest()=='2369a6a9fedafdfec9bf17fea8793e2b1ce0c6a3fbb479f3ba2af966fcbee51d'
def total(a):
    return np.asarray(a)[idx].sum(axis=1)
def estimate(a,b,scale=100):
    num,den=np.asarray(a),np.asarray(b)
    denom=total(den)
    assert len(num)==len(den)==374 and denom.min()>0
    return [scale*num.sum()/den.sum(),*np.percentile(scale*total(num)/denom,[2.5,97.5])]
def bytile(df,series):
    return series.groupby(df.tile).sum().reindex(order,fill_value=0)
def put(rows,columns,name):
    save(pd.DataFrame(rows,columns=columns.split()),name)

# Tables 1, 4, 5 and S1–S2. The 8 px / 20% row is shared.
contrasts=[]
for (h,b),group in t.groupby(['threshold','budget']):
    x=group.set_index('tile').loc[order]
    assert len(x)==374 and x.N.sum()==339936
    fixed=x.fC-x.fG
    updated=x.dC-x.dG
    for name,a,den in [('fixed_pp',fixed,x.B),('dynamic_pp',updated,x.B),('delta_pp',updated-fixed,x.B),('changed_pct_all',x.anychange,x.N)]:
        contrasts.append([h,b,name,*estimate(a,den)])
    if h==8 and b==.2:
        assert np.allclose(estimate(updated,x.B),[1.305,-2.151,5.885],atol=.00051)
        n677=(idx==order.get_loc('AOI_2_Vegas_677')).sum(1)
        reverse=total(fixed)*total(updated)<0
        assert reverse.sum()==3907
        assert np.bincount(np.minimum(n677,2),weights=reverse).tolist()==[229,1926,1752]
put(contrasts,'threshold budget metric estimate lo hi','contrasts')
x=t.groupby(['threshold','budget']).sum(numeric_only=True).reset_index()
for k in 'PCG':
    x['reduction_'+k]=100*(1-x['d'+k]/x.B)
x['fixed_net']=x.fC-x.fG
x['updated_net']=x.dC-x.dG
x['joint']=x.anychange-x.appeared-x.disappeared-x.flipped
save(x,'budget_threshold')

# Tables 2, 3 and S5–S7. n is the multiplicity of a status tuple.
rec=[]
for source in ['states','unordered']:
    s=read(source)
    assert (s.n>0).all() and s.tile.nunique()==374
    f=s.fC+2*s.fG
    r=s.rC+2*s.rG
    table=np.zeros((4,4),dtype=int)
    np.add.at(table,(f,r),s.n)
    net=(s.rC-s.rG)-(s.fC-s.fG)
    anychange=bytile(s,s.n*(f!=r))
    anylink=bytile(s,s.n*((s.linkC+s.linkG)>0))
    B=bytile(s,s.n*s.baseline)
    joint=table[0,3]+table[3,0]
    C=bytile(s,s.n*(r==1))
    G=bytile(s,s.n*(r==2))
    row=[source,s.n.sum(),B.sum(),anychange.sum(),joint,anylink.sum(),((s.fC-s.fG)*s.n).sum(),(C-G).sum()]
    rec.append(row)
    if source=='unordered':
        assert row[1:]==[298843,26047,1290,678,1329,-146,332]
        continue
    assert row[1:]==[339936,27970,1327,692,1366,-136,365]
    assert np.array_equal(B,main.B) and np.array_equal(anychange,main.anychange)
    assert np.array_equal(C+G,main.switch)
    labels=['neither','C_only','G_only','both']
    save(pd.DataFrame(table,index=labels,columns=labels).rename_axis('fixed').reset_index(),'transition')
    turnover=s.loc[f!=r].groupby(net[f!=r]).n.sum()
    assert turnover.to_dict()=={-1:67,0:692,1:568}
    print('Changed pairs by contribution to the C minus G count:',turnover.to_dict())
    u=read('edits').query('edited>0 and remaining>0').tile.unique()
    assert len(u)==58 and main.loc[u].N.sum()==58000 and anychange.loc[u].sum()==1327
    print('Any change of dependent links (%), estimate and limits:',estimate(anylink,main.N))
    inv=[]
    for k in 'PCG':
        old,new=s['f'+k],s['r'+k]
        F=bytile(s,s.n*old)
        R=bytile(s,s.n*new)
        assert np.array_equal(F,main['f'+k]) and np.array_equal(R,main['d'+k])
        miss=bytile(s,s.n*(new>old))
        extra=bytile(s,s.n*(old>new))
        inv.append([k,F.sum(),R.sum(),R.sum()-miss.sum(),miss.sum(),*estimate(miss,R),extra.sum(),*estimate(extra,F)])
    put(inv,'method fixed updated joint missed omission_pct lo1 hi1 extra excess_pct lo2 hi2','inventories')
    region=pd.DataFrame(dict(area=main.area,N=main.N,changed=anychange,link_set=anylink,C_only=C,G_only=G))
put(rec,'unit N baseline changed joint any_link fixed_net updated_net','directions')
a=main.fC-main.fG
b=main.dC-main.dG
loo=pd.DataFrame(dict(fixed=a.sum()-a,recomputed=b.sum()-b,changed=main.anychange.sum()-main.anychange))
loo['reversal']=loo.fixed*loo.recomputed<0
assert set(loo.index[~loo.reversal])=={'AOI_2_Vegas_458','AOI_2_Vegas_677'}
save(loo.reset_index().rename(columns={'tile':'excluded_tile'}),'leave_one_out')

# Table 6 and S4 use archived sample counts, not newly sampled trips.
d=read('demand')
d['fixed_net']=d.fC-d.fG
d['updated_net']=d.dC-d.dG
assert (d.fixed_net==d.static).all() and (d.updated_net==d.dynamic).all()
save(d[['prior','scope','omit','N','B','fixed_net','updated_net']],'demand')
cov=read('coverage')
assert cov[['records','ordered','unordered','ntile']].sum().tolist()==[3893,3741,3381,23]

# Tables 7, S3 and Section S4. Error fields in errors.csv are sums, not averages.
e=read('errors')
assert np.allclose(e.G-e.C,e.gap,atol=1e-8)
valid=bytile(e,e.n)
assert valid.sum()==177793
x=estimate(bytile(e,e.gap),valid,1)
print('G minus C length error (pp), estimate and limits:',x)
assert np.allclose(x,[-.005329,-.031946,.019968],atol=.00000051)
groups=[]
for k,mask in [('only_C',e.rC>e.rG),('only_G',e.rG>e.rC),('same_status',e.rC==e.rG),('all',e.n>0)]:
    v=e[mask].sum(numeric_only=True)
    groups.append([k,v.n,v.worse,v.better,v.n-v.worse-v.better,v.gap/v.n,v.gap/valid.sum()])
put(groups,'subset N G_higher G_lower ties mean_pp contribution_pp','main_error')
z=e[e.rC!=e.rG]
region['valid']=bytile(z,z.n)
region['higher']=bytile(z,z.worse.where(z.rC==1,z.better))
assert region.valid.sum()==937 and region.higher.sum()==632
print('Original discordant pairs, proportion higher (%):',estimate(region.higher,region.valid))
save(region.groupby('area').sum().reset_index(),'regions')

# Figure 6. The two collections overlap. Their columns have different definitions.
bubbles=main[['area','appeared','disappeared']].copy()
assert int(main.flipped.sum())==0
bubbles['joint']=main.anychange-main.appeared-main.disappeared
bubbles=bubbles.rename(columns={'appeared':'new','disappeared':'resolved'})
bubbles['C_only']=region.C_only
bubbles['G_only']=region.G_only
bubbles=bubbles.groupby('area').sum().loc[['Vegas','Shanghai','Paris','Khartoum'],['joint','new','resolved','C_only','G_only']]
assert bubbles.sum().tolist()==[692,518,117,944,579]
save(bubbles.reset_index(),'fig6_counts')

# Table S8 and Figure 7. Both signs refer to the unexposed side.
p=read('lengths')
assert len(p)==2073 and (p.reference>0).all() and p.tile.nunique()==22
p['gap']=100*(abs(p.length_C-p.reference)-abs(p.length_G-p.reference))*(1-2*p.exposed_C)/p.reference
p['higher']=p.gap>0
assert p.higher.sum()==1401 and (p.gap<0).sum()==672
assert (p.higher & (p.length_C>p.reference) & (p.length_G>p.reference)).sum()==1080
vegas=p.tile.str.contains('Vegas')
restrictions={'all':p.tile.notna(),'earlier':p.earlier_screen,'omit677':p.tile!='AOI_2_Vegas_677','outside':~vegas,'Vegas':vegas,'Shanghai':p.tile.str.contains('Shanghai')}
for name in ['uniform','short','long']:
    restrictions[name]=p.samples.str.contains(name)
restrictions.update(G_unexposed=p.exposed_C==1,C_unexposed=p.exposed_C==0)
s8=[]
for k,mask in restrictions.items():
    v=p[mask]
    s8.append([k,len(v),v.higher.sum(),100*v.higher.mean(),v.gap.mean(),v.gap.median(),100*v.groupby('tile').higher.mean().mean()])
    if k in ('all','earlier'):
        count=bytile(v,v.higher*0+1)
        ci=estimate(bytile(v,v.higher),count)
        ci2=estimate(bytile(v,v.gap),count,1)
        print(k,'conditional higher (%) and mean gap (pp):',ci,ci2)
        if k=='all':
            assert np.allclose(ci,[67.58,50.69,77.81],atol=.0051)
            assert np.allclose(ci2,[8.48,1.02,21.73],atol=.0051)
put(s8,'subset N higher pair_pct mean_pp median_pp tile_pct','conditional')
box=[]
for key in ('all','omit677','outside','Vegas','Shanghai'):
    t=p.loc[restrictions[key],'gap']
    box.append([key,len(t),*np.percentile(t,[10,25,50,75,90],method='linear'),t.mean()])
put(box,'subset N p10 p25 p50 p75 p90 mean','fig7_quantiles')
print('PASS. See the generated CSV tables. This is a statistical replication from derived records.')
