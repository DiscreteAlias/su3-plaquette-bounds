from join23 import *
def jointrows(s,records):
 L=list(problems(s));assert len(L)==32
 for j,data in records:
  assert type(j)is int and 0<=j<32
  s.ge('joint24.'+L[j][0][0],bill(L[j],data))
def newrows(s):
 r=read('cost24')
 assert [j for j,x in r[:32]]==list(range(32))
 assert r[32:46]==read('joinfullio')
 jointrows(s,r)
 print('Joint cost supports',len(r),len(s.rows))
