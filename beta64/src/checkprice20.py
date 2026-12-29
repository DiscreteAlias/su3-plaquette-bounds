"""Column-by-column sufficient price test with no upper caps. Assumes nonnegativity.
Checks the whole supplied system even if only some rows carry a price."""
def nodamage(s,prices,b):
 j=len(s.eq)
 assert s.onevec=={s.one:1} and prices[j]==b and b<10**23
 assert len(prices)==len(s.rows)+j+1 and all(type(q) is int for q in prices)
 assert min(prices[j+1:])>=0
 out=[0]*len(s.k)
 entries=0
 for row,q in zip(s.eq+[s.onevec]+s.rows,prices):
  a=max(map(abs,row.values()))
  assert a>0 and type(a)is int
  for k,c in row.items():
   entries+=1
   assert type(k)is int and 0<=k<len(out) and type(c)is int
   if q:
    whole,remainder=divmod(c*q,a)
    out[k]+=whole+int(bool(remainder))
 out[s.y]-=10**23
 assert max(out)<=0
 print('Cap-free price PASS',b,'entries',entries,'positive prices',sum(q>0 for q in prices[j+1:]),'max excess',max(out))
