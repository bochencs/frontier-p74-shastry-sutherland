import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','RAYON_NUM_THREADS']:
    os.environ[key] = '1'
import sys
from ast import literal_eval
from pathlib import Path
from tempfile import gettempdir
from itertools import product, combinations
from collections import defaultdict
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
import scipy.linalg as la
import clarabel
from lattice import axis, triangles


def checkpoint(shape, level):
    return Path(os.environ.get('SS_CHECKPOINT_DIR', gettempdir())) / f'ss{shape}_{level}.npz'

cross = [(0,0),(1,0),(-1,0),(0,1),(0,-1)]
square = [(0,0),(1,0),(1,1),(0,1)]
shapes = {'5':cross, '6':square+[(2,0),(2,1)], '7':cross+[(1,1),(-1,-1)],
          '7a':cross+[(2,0),(-2,0)],'7b':cross+[(0,2),(0,-2)],
          '8a':cross+[(2,0),(1,1),(1,-1)],'6a':cross+[(1,1)],
          '7c':cross+[(1,1),(-1,1)],'7d':cross+[(1,1),(1,-1)],
          '8':square+[(-1,0),(1,-1),(2,1),(0,2)], '9':list(product(range(-1,2),repeat=2))}


def maps(points, target):
    for swap, first, second in product(range(2),(-1,1),(-1,1)):
        rotated = [(first*point[swap],second*point[1-swap]) for point in points]
        for anchor in target:
            offset = tuple(anchor[index]-rotated[0][index] for index in range(2))
            if axis(offset) != swap:
                continue
            placed = [(col+offset[0],row+offset[1]) for col,row in rotated]
            if set(placed) <= set(target):
                yield tuple(target.index(point) for point in placed), tuple((first,second)[1-axis(point)] for point in placed)


identity = np.eye(4)
number = np.diag([0.,1,1,1])
total = np.diag([0.,1,0,-1])
raising = np.zeros((4,4))
raising[1,2] = raising[2,3] = np.sqrt(2)
diff = np.zeros((4,4))
diff[0,2] = diff[2,0] = 1
change = np.zeros((4,4))
change[1,0], change[0,3] = -np.sqrt(2), np.sqrt(2)


def dot(left,right):
    return np.kron(left[0],right[0]) + (np.kron(left[1],right[1].T)+np.kron(left[1].T,right[1]))/2


spin = total,raising
transition = diff,change
tt = dot(spin,spin)
td = dot(spin,transition)
nn = np.kron(number,number)


def basis(points):
    size = len(points)
    powers = 4**np.arange(size)[::-1]
    digits = np.arange(1,4**size)[:,None]//powers%4
    digits = digits[np.array([0,1,0,-1])[digits].sum(1)==0]
    lookup = np.full(4**size,-1)
    lookup[digits@powers] = np.arange(len(digits))
    def lift(ids, matrix):
        local = 4**np.arange(len(ids))[::-1]
        labels = digits[:,ids]@local
        offsets = (np.arange(len(matrix))[:,None]//local%4)@powers[list(ids)]
        edges = sp.csr_matrix(matrix)[labels].tocoo()
        rows = lookup[(digits@powers)[edges.row]+offsets[edges.col]-offsets[labels[edges.row]]]
        if min(rows)<0:
            raise ValueError('vacuum or magnetization leakage')
        return sp.csr_matrix((edges.data,(rows,edges.row)),shape=(len(digits),)*2)
    sym = list(maps(points,points))
    generators = []
    for perm, signs in sym:
        if perm == tuple(range(size)) or any(perm[perm[index]]!=index for index in range(size)):
            continue
        generators.append((lookup[digits@powers[list(perm)]],np.prod(np.where(digits==0,signs,1),axis=1)))
    generators.append((lookup[np.array([0,3,2,1])[digits]@powers],(-1)**(digits==0).sum(1)))
    blocks = [sp.eye(len(digits),format='csr')]
    for perm,signs in generators:
        action = sp.csr_matrix((signs,(perm,np.arange(len(perm)))),shape=(len(perm),)*2)
        new = []
        for block in blocks:
            reduced = (block.T@action@block).tocsr()
            if np.max(np.abs(np.abs(reduced.data)-1))>1e-8 or reduced.nnz!=block.shape[1]:
                new.append(block)
                continue
            for parity in (-1,1):
                keep = np.flatnonzero((reduced.indices>np.arange(reduced.shape[0])) | (parity*reduced.diagonal()>.5))
                if len(keep):
                    part = block[:,keep]+parity*(action@block[:,keep])
                    new.append((part@sp.diags(1/np.sqrt(part.power(2).sum(0).A1))).tocsr())
        blocks = new
    scale = sp.diags(1/np.sqrt((digits!=0).sum(1)))
    return lift, sym, [scale@block for block in blocks]


def operators(points,level,export=False):
    lift,sym,blocks = basis(points)
    groups = defaultdict(list)
    words = defaultdict(list)
    def expression(name,ids):
        if name=='n':
            return [('n',*ids)]
        def pair(kind,first,second):
            if kind=='nn':
                return [('n',first),('n',second)]
            if kind=='quad':
                return [('t',first,second)]*2
            return [('d' if kind=='td' else 't',first,second)]
        if isinstance(name,tuple) and name[0]=='path':
            tags = ['tt','td','quad']
            return pair(tags[name[1]],*ids[:2])+pair(tags[name[2]],*ids[1:])
        tag = name if isinstance(name,str) else name[0]
        return pair(tag,*ids[:2])+[('n',index) for index in ids[2:]]
    def add(name,ids,mat,odd=(),exchange=False):
        orbit = {}
        for perm,signs in sym:
            image = tuple(perm[index] for index in ids)
            if exchange and image[0]>image[1]:
                image = (image[1],image[0])+image[2:]
            sign = int(np.prod([signs[index] for index in odd]))
            if image in orbit and orbit[image]!=sign:
                return
            orbit[image] = sign
        if ids!=min(orbit):
            return
        words[name].append([expression(name,image) for image in orbit])
        if export:
            groups[name].append((ids,0))
            return
        groups[name].append((ids,sum(sign*lift(image,mat) for image,sign in orbit.items())/len(orbit)))
    for index in range(len(points)):
        add('n',(index,),number)
    for source,target,sign in triangles(points):
        if target not in points:
            continue
        first,second = points.index(source),points.index(target)
        for name,mat in [('tt',tt),('td',sign*td),('nn',nn),('quad',tt@tt)]:
            add(name,(first,second),mat,(second,) if name=='td' else ())
            if level>=3:
                for third,point in enumerate(points):
                    if third in (first,second):
                        continue
                    delta = tuple((point[coord]-source[coord]) for coord in (axis(source),1-axis(source)))
                    key = (-sign*delta[0],abs(delta[1]))
                    if min(abs(key[0]),abs(key[0]-1))+key[1]==1:
                        add((name,key),(first,second,third),np.kron(mat,number),(second,) if name=='td' else ())
    for first,second in combinations(range(len(points)),2):
        source,target = points[first],points[second]
        if axis(source)!=axis(target):
            continue
        key = tuple(abs(source[coord]-target[coord]) for coord in (axis(source),1-axis(source)))
        for name,mat in [('tt',tt),('nn',nn),('quad',tt@tt)]:
            add((name,key,'pair'),(first,second),mat,exchange=True)
    if level>=4:
        for start,middle,side in triangles(points):
            if middle not in points:
                continue
            for _,end,other in triangles([middle]):
                if end not in points:
                    continue
                ids = tuple(map(points.index,[start,middle,end]))
                for left,first in enumerate([tt,side*td,tt@tt]):
                    for right,second in enumerate([tt,other*td,tt@tt]):
                        odd = ([ids[1]] if left==1 else [])+([ids[2]] if right==1 else [])
                        mat = np.kron(first,identity)@np.kron(identity,second)
                        add(('path',left,right),ids,(mat+mat.T)/2,odd)
    if level>=5:
        edges = {(points.index(source),points.index(target)):sign for source,target,sign in triangles(points) if target in points}
        bond = {}
        if not export:
            for (first,second),sign in edges.items():
                for tag,mat in [('t',tt),('d',sign*td)]:
                    bond[tag,first,second] = lift((first,second),mat)
            for index in range(len(points)):
                bond['n',index] = lift((index,),number)
        patterns = list(product('td',repeat=3))+list(product('td','n','td'))+list(product('td','td','n'))+list(product('n','td','td'))
        for ids in product(range(len(points)),repeat=4):
            if len(set(ids))<4 or not all(edge in edges for edge in zip(ids,ids[1:])):
                continue
            orbit = sorted({tuple(perm[index] for index in ids) for perm,_ in sym})
            if orbit[0]!=ids:
                continue
            for pattern in patterns:
                name = ('chain',pattern, (ids[-1],ids[0]) in edges)
                items = []
                value = 0
                for image in orbit:
                    word = [(tag,image[pos],image[pos+1]) if tag!='n' else ('n',image[3 if pos==2 else pos]) for pos,tag in enumerate(pattern) if tag!='n' or pos!=1]
                    items.append(word)
                    if not export:
                        term = bond[word[0]]
                        for factor in word[1:]:
                            term = term@bond[factor]
                        value += (term+term.T)/(2*len(orbit))
                groups[name].append((ids,value))
                words[name].append(items)
    matrices = [groups['n'][0][1],groups['tt'][0][1]+groups['td'][0][1]]
    labels = ['cost','g']
    formulas = [[(1,words['n'][0])],[(1,words['tt'][0]),(1,words['td'][0])]]
    for name,items in groups.items():
        for position,(ids,mat) in enumerate(items[1:],1):
            matrices.append(mat-items[0][1])
            labels.append(str((name,ids,items[0][0])))
            formulas.append([(1,words[name][position]),(-1,words[name][0])])
    if export:
        return labels,formulas
    return labels, [[(block.T@mat@block).tocsr() for mat in matrices] for block in blocks]


def solve(cuts,center,penalty):
    arrays,cones = [],[]
    for cut in cuts:
        rows,cols = np.tril_indices(cut.shape[1])
        arrays.append(cut[:,rows,cols].T*np.where(rows==cols,1,np.sqrt(2))[:,None])
        cones.append(clarabel.PSDTriangleConeT(cut.shape[1]))
    count = len(cuts[0])-1
    arrays.append(np.vstack([np.eye(count+1)[0]*2+sign*np.eye(count+1)[1:] for sign in (-1,1)]))
    cones.append(clarabel.NonnegativeConeT(2*count))
    data = np.vstack(arrays)
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    result = clarabel.DefaultSolver(penalty*sp.eye(count,format='csc'),-np.eye(count)[0]-penalty*center[1:],sp.csc_matrix(-data[:,1:]),data[:,0],cones,settings).solve()
    return np.r_[1,result.x]


def search(shape,level):
    points = shapes[shape]
    labels,blocks = operators(points,level)
    print(shape,len(labels),[block[0].shape[0] for block in blocks],flush=True)
    weights = np.zeros(len(labels))
    weights[:2] = [1,.5]
    for index,label in enumerate(labels):
        if index>1 and label.startswith("('n',"):
            weights[index] = len({perm[literal_eval(label)[1][0]] for perm,_ in maps(points,points)})/len(points)
    if level>3:
        prior = np.load(checkpoint(shape, level-1))
        if list(prior['labels']) != labels[:len(prior['weights'])]:
            raise ValueError('wrong checkpoint basis')
        weights[:len(prior['weights'])] = prior['weights']
    center = weights.copy()
    spaces = [np.empty((block[0].shape[0],0)) for block in blocks]
    best = 0
    for iteration in range(240):
        cuts,lowest = [],1
        for index,block in enumerate(blocks):
            matrix = sum(value*mat for value,mat in zip(weights,block))
            if matrix.shape[0]<350:
                vals,vectors = la.eigh(matrix.toarray(),subset_by_index=(0,min(5,matrix.shape[0]-1)))
            else:
                try:
                    vals,vectors = sla.eigsh(matrix,k=5,which='SA',tol=1e-6)
                except sla.ArpackNoConvergence:
                    vals,vectors = sla.eigsh(matrix,k=3,which='SA',tol=1e-6,ncv=48)
            lowest = min(lowest,vals[0])
            space = spaces[index]
            fresh = vectors[:,vals<1e-7][:,:2]
            if fresh.size:
                fresh -= space@(space.T@fresh)
                orth,singular,_ = la.svd(fresh,full_matrices=False)
                space = np.column_stack((space,orth[:,singular>1e-5]))
                spaces[index] = space
            cuts.append(np.array([space.T@(mat@space) for mat in block]))
        feasible = weights[1]/(1-len(points)*lowest) if lowest<0 else weights[1]
        if feasible>best:
            best = feasible
            center = weights.copy()
            np.savez(checkpoint(shape, level),weights=weights,labels=labels,lowest=lowest)
        print(iteration,weights[1],lowest,best,[cut.shape[1] for cut in cuts],flush=True)
        if lowest>-1e-8 and iteration>2 and np.linalg.norm(weights-previous)<1e-4:
            break
        previous = weights
        weights = solve([cut for cut in cuts if cut.shape[1]],center,(3 if iteration<40 else .5) if level>3 else (0.25 if iteration<20 else .03))
        for index,cut in enumerate(cuts):
            if cut.shape[1]>=14:
                spaces[index] = spaces[index]@la.eigh(np.einsum('i,ijk->jk',weights,cut))[1][:,:8]


if __name__=='__main__':
    search(sys.argv[1],int(sys.argv[2]))
