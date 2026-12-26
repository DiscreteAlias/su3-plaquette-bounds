"""The checker must reject four damaged certificates without modifying the originals."""
import contextlib,io
from verify import run
from positive import pivots
for mode in ['sign','mass','multiplier','empty']:
    try:
        with contextlib.redirect_stdout(io.StringIO()):run(negative=mode)
    except ArithmeticError as err:
        print('Rejected',mode,'because of',err)
    else:raise ArithmeticError('accepted '+mode)
try:pivots([[1,2],[2,1]])
except ArithmeticError: print('Rejected an indefinite matrix with positive diagonal.')
else:raise ArithmeticError('accepted an indefinite matrix')
