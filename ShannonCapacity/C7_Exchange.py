"""Run with Python 3.11+ in the anc directory of Abdul-Hadi's arxiv.tar.gz,
commit d71ea4a4d911b7b5bdbae20b9dfc9c2e08e400ff. No search is required.
The original JSON is unchanged. Uses the author's unmodified verify.py.
"""
from pathlib import Path
import hashlib, json
import verify as v

def require(b):
    if not b:
        raise ValueError("certificate check failed")

def main():
    raw=(v.DATA/'code.json').read_bytes()
    require(hashlib.sha256(raw).hexdigest()=='c2f14e28630143e27b77d7c61fa2487ace57f971c86c8df2e489ebffc10b4861')
    doc=json.loads(raw)
    fs,books,ten=v.unpack(doc)
    rows=books['5']
    row=rows.pop(153)
    require(row==[329,140,332,140,333])
    U={24,8007,8693,8706,12029,12281}
    V={24,8007,8706,12281}
    A={10708,15075}
    D={6110,12277,13065,13677,15910,16046}
    old,new=15643,15685
    require(all(v.mask(v.turn(x))==1 for x in U|V|A))
    require(all(v.mask(v.turn(x))==2 for x in D|{new}))
    require(v.mask(v.turn(old))==3)
    def factor(S):
        fs.append(tuple(sorted(S)))
        return len(fs)-1
    def split(r,box):
        # Lexicographic disjoint difference followed by the changed box.
        p=list(r)
        for j,S in enumerate(box):
            orig=set(fs[p[j]])
            require(S<=orig)
            if orig-S:
                q=p.copy()
                q[j]=factor(orig-S)
                rows.append(q)
            p[j]=factor(S)
        require(old in fs[p[-1]] and new not in fs[p[-1]])
        p[-1]=factor(set(fs[p[-1]])-{old}|{new})
        rows.append(p)
    split(row,[U,A,V,A])
    # The first difference with the same first coordinate and second outside A.
    rest=next(r for r in rows if set(fs[r[0]])==U and set(fs[r[1]])==D and r[2:]==row[2:])
    rows.remove(rest)
    split(rest,[U,D,V,D])
    result=v.verify(fs,books,ten,switches=doc['switches'],variants=doc['variants'])
    require(tuple(result['side_counts']['5'])==(6682859228271,2171271876875+960))
    M=int(result['M'])
    require(M>int(doc['M']))
    print('M =',M)
    print('gain =',M-int(doc['M']))
    print('lower =',result['lower'])
    a=int(result['lower'].replace('.',''))
    require(a**700<M*10**21000<(a+1)**700)
    print('All checks passed.')
if __name__=='__main__':
    main()
