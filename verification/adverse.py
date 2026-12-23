"""Adversarial checks on a temporary in-memory copy. Standard library only."""
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO

src = Path(__file__).with_name('check.py').read_text(encoding='utf-8')
cases = [
 ('bad length','33588278610921592','33588278610921593','H'),
 ('missing order','(1,2,3,4,6,12)','(1,2,3,4,6)','loss histogram'),
 ('raised margin','130*loglow(Q(2))>90','130*loglow(Q(2))>91','double test'),
 ('wrong real bin','117628081,(6','117628082,(6','real enclosure'),
 ('wrong complex bin','122427890,(9','122427891,(9','pair enclosure'),
 ('wrong pair formula','s[k]**2-s[2*k]','s[k]**2+s[2*k]','controls'),
 ('dropped sign','(-3,-2,2,3)','(-3,-2,2)','four inventory'),
 ('omitted extra heights','n>=12 and not unit','n>=11 and not unit','inventory'),
 ('missed unit edge','range(2,24)','range(2,23)','inventory')]
for name,old,new,tag in cases:
    if src.count(old)!=1:
        raise RuntimeError(('bad mutation',name))
    scope={'__name__':'variant'}
    exec(compile(src.replace(old,new),'altered-check.py','exec'),scope)
    try:
        with redirect_stdout(StringIO()):
            scope['run']()
    except ValueError as e:
        if str(e)!=tag:
            raise
        print('Rejected',name)
    else:
        raise ArithmeticError(('escaped',name))
