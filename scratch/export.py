import json
import sys
from collections import Counter
from pathlib import Path
from search import checkpoint, operators, shapes, np


def export(shape, level, target, path, replay=False):
    points = shapes[shape]
    labels, formulas = operators(points, level, True)
    if replay:
        weights = json.loads(Path(__file__).with_name('rounded.json').read_text())
        if (shape, level) != ('9', 4) or len(weights) != len(labels):
            raise ValueError('wrong replay basis')
    else:
        data = np.load(checkpoint(shape, level))
        if labels != list(data['labels']):
            raise ValueError('wrong search basis')
        weights = [round(value*10**9) for value in data['weights']]
    factors = Counter()
    for value, formula in zip(weights, formulas):
        for sign, orbit in formula:
            if 8 % len(orbit):
                raise ValueError('orbit size')
            for word in orbit:
                factors[tuple(word)] += value*sign*(8//len(orbit))
    cost = sum(value for word,value in factors.items() if len(word)==1 and word[0][0]=='n')
    coupling = sum(value for word,value in factors.items() if len(word)==1 and word[0][0]=='d')
    for word in factors:
        factors[word] *= target*len(points)
    for index in range(len(points)):
        factors[(('n',index),)] += 100000*coupling-target*cost
    result = dict(points=points, g=[target,100000], denominator=100000*coupling*len(points),
                  terms=[[value,word] for word,value in sorted(factors.items()) if value])
    Path(path).write_text(json.dumps(result, separators=(',',':'))+'\n')


if __name__=='__main__':
    export(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4], '--replay' in sys.argv[5:])
