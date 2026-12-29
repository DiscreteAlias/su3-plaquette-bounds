from opt19 import *
import star19,ray
def restrict(s,indices):
 s.rows=[s.rows[i]for i in indices];s.tags=[s.tags[i]for i in indices]
def before():
 s=State();s.build();add(s,read('early'))
 return s
def base19():
 s=before();restrict(s,read('selection'));star19.apply(s)
 return s
