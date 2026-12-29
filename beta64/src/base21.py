from further20 import *
def prior21():
 s=prior();last(s,read('cuts0'))
 for i in range(1,7):impose(s,read('extraj'+str(i)))
 assert (len(s.k),len(s.eq),len(s.rows))==(16840,3590,31465)
 return s
