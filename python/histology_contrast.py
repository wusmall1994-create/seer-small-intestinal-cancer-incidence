from pathlib import Path
import sys
import csv,math,collections
import matplotlib.pyplot as plt
from PIL import Image
root, scratch, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
def read(f,sep=','):
 with f.open(encoding='utf-8-sig') as h:return list(csv.DictReader(h,delimiter=sep))
ages=list(range(20,50,5))
weights=[18257225,17722067,19511370,22179956,22479229,19805793,]
nen={8013,*range(8041,8046),*range(8150,8154),*range(8155,8159),*range(8240,8243),8246,8248,8249}
ad={8140,*range(8143,8146),8210,8211,8220,8221,8255,*range(8260,8264),8310,8480,8481,8490}
counts=collections.Counter()
for r in read(scratch / '11R_positive.csv'):
 h=int(r['histology']); g='Neuroendocrine neoplasms' if h in nen else 'Adenocarcinoma' if h in ad else 'GIST' if h==8936 else 'Other'
 counts[int(r['age']),int(r['year']),g]+=int(r['count'])
pop={}
for r in read(next(root.glob('11P*.txt')),'\t'):
 a=next(iter(r.values()))[:2]
 if a.isdigit() and int(a) in ages:pop[int(a),int(r['YEAR_SINGLE_2000_2023'])]=int(r['Population'])
groups=['Neuroendocrine neoplasms','Adenocarcinoma','GIST','Other']
def rates(s,e):
 v=rate=0; rr=collections.Counter()
 for age,w in zip(ages,weights):
  q=1e6*w/sum(weights)/sum(pop[age,y] for y in range(s,e+1))
  for g in groups:
   k=sum(counts[age,y,g] for y in range(s,e+1));rr[g]+=q*k;v+=q*q*k
 return rr,v
def write(name,rows):
 with (out/name).open('w',newline='') as f:
  w=csv.writer(f);w.writerows(rows)
a,v=rates(2001,2005);b,u=rates(2017,2021);delta=[b[g]-a[g] for g in groups];d=delta[0]-sum(delta[1:]);se=math.sqrt(v+u);lo=d-1.95996398454*se;hi=d+1.95996398454*se
assert abs(sum(delta)-3.44713341713198)<1e-9
write('SEER17_primary_contrast.csv',[['nen_change','remaining_change','contrast','standard_error','lower95','upper95'],[delta[0],sum(delta[1:]),d,se,lo,hi]])
years=list(range(2000,2024,4));panel=[rates(y,y+3)[0] for y in years]
write('SEER17_four_year_rates.csv',[['period',*groups]]+[[f'{y}-{y+3}',*[r[g] for g in groups]] for y,r in zip(years,panel)])
fig,ax=plt.subplots(figsize=(7.4,4.4),layout='constrained')
for g,m in zip(groups,'osD^'):ax.plot(range(6),[r[g] for r in panel],label=g,marker=m)
ax.set_xticks(range(6),[f'{y}–{y+3}' for y in years],fontsize=9);ax.set_ylim(bottom=0);ax.set_ylabel('Cases per million person-years');ax.spines[['right','top']].set_visible(False);ax.legend(frameon=False);fig.savefig(out / 'periods.png',dpi=300);fig.savefig(out / 'periods.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
print(d,lo,hi)
