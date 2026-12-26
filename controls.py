from disk import read,check
from pathlib import Path
from tempfile import TemporaryDirectory
count=0
for row in read('unstable.json'):
    for change in [dict(k=1),dict(k=True),dict(s=0),dict(h=row['epsilon']),
                   dict(gain=0),dict(radius=row['re']),dict(h=0),dict(im=0),
                   dict(re='1/100'),dict(unused=True),dict(gain='2'),dict(h='nan')]:
        try:check(row|change)
        except ValueError:count+=1
        else:raise AssertionError(change)
with TemporaryDirectory() as tmp:
    path=Path(tmp)/'duplicate'
    path.write_text('{"k":8,"k":15}')
    try:read(path)
    except ValueError:count+=1
    else:raise AssertionError('duplicate')
print('rejected records',count)
