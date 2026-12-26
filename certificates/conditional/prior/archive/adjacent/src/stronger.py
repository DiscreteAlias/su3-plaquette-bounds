from linear import *
from full import full
if __name__=='__main__':
    src=sys.argv[1]
    f=sys.argv[2] if len(sys.argv)>2 else src
    data=run(f)
    x=json.loads((here.parent/'results'/src/'interior.json').read_text())
    y=primal(data,x)
    out=here.parent/'results'/f/'strong.json'
    full(data,y)
    out.write_text(json.dumps(y))
