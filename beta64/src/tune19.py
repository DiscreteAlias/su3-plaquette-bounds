from star19 import *
def lifts(s):
 v=[vv(s.k['old',i])for i in st.names[:13]]
 bins=[t for t in s.k if t[0]=='cnt']
 v+=[{s.k[y]:1 for y in bins if y[1][:6]+(y[1][6]+y[1][7],)==g} for g in st.grid]
 return v
def include(s,params):
 v=lifts(s);gen=generator()
 for name in params:
  assert name.split(':')[0] in {'star','op','rot','split','rate','filter','reject','site','wing','adj'}
  r=gen(name)
  s.ge('tune-'+name.split(':')[0],mix(*[(f,a)for f,a in zip(r,v)if f]))
