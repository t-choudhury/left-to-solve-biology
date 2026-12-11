# Tanglegram crossing bounds at 22 and 23 leaves

The extremal crossing numbers satisfy **93 ≤ γ(22) ≤ 99** and **100 ≤ γ(23) ≤ 109**. The lower endpoints are exact for the two examples in this note; neither upper endpoint is claimed to be attained.

Contributor: [@t-choudhury](https://github.com/t-choudhury). AI assistance was used in discovery, verification and writing. The 22-leaf witness extends the 21-leaf construction in [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), itself derived from jaykobdetar’s 20-leaf witness in [#52](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/52). The 23-leaf witness extends that 22-leaf witness.

## Upper bounds

The signed-matrix representation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). If C(n,2) is the number of leaf pairs and A is the greatest signed agreement, the best layout costs (C(n,2)−A)/2 crossings. Thus a crossing number of at least 100 for n=22 requires A≤31. For n=23, reaching 110 crossings requires A≤33.

Use the weighted common-cherry determinant sieve in [#129](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/129) and the grouped implementation from [#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), without assuming any of their numerical endpoints. When each label under a right split is coloured by child side, let r,b be the total red and blue weights; the sum of absolute coefficients in that signed column is at least r+b−gcd(r,b) by telescoping the local determinant inequality. Common cherries are contracted to weight-two leaves and contribute one separately. Each child side consisting entirely of heavy leaves multiplies a coefficient divisor d by two. Exclusive opposite cherry rows supply unit entries to noncherry columns and can be chosen to align with the other row signs. If z such entries are assigned to a column, its expected optimised agreement is at least z+d·w(ceil((r+b−gcd(r,b)−z)/d)), where w(k) is the expectation of the absolute sum of k fair signs. The inequality follows from the chord bound for replacing a symmetric coefficient by independent unit signs after scaling by d. Here z=0 if d>1, since each exclusive cherry uses two light endpoints. Minimise over masks of common cherries and all allowable assignments of exclusive rows, relaxing endpoint reuse across columns. Both directions must pass that necessary score cutoff.

At n=22 and cutoff 31, 71,451 of 1,563,372 ordinary shapes pass the initial unweighted filter. The minimum of the maximum of the two directional scores for each possible common count, in units of 1/256, is [7958,8006,8006,8166,8262,8390,8518,8646,8774,9222,10293,13952]. All exceed 31. At n=23 and cutoff 33, 190,468 of 3,626,149 ordinary shapes pass the first filter; the corresponding minima are [8457,8457,8585,8713,8841,8969,9097,9225,9353,9449,10211,12778]. All exceed 33. No pairs survive either screen, and neither calculation enumerates the label matchings.

## Witnesses and replay

For n=22, add label 21 next to label 18 on the left and next to the root-left subtree on the right of the known 21-leaf seed. For n=23, the attached pair is an attaining example from the single-graft neighbourhood of that 22-leaf seed. The search found crossings 100 among its 1,849 candidate placements. It does not purport to exhaust all 23-leaf tanglegrams. Independent full signed-matrix Gray-code calculations verify each reported lower bound in both orientations, with one row sign fixed by simultaneous sign reversal. There is no graph-search pruning in these witness checkers.

Extract the following sources to a new directory and run `bash run-22-23.sh` with Python 3.12 and a C++20 compiler. The extracted sources and witnesses were run with networking disabled. This is a human-review note, not an assertion of hosted-checker acceptance.

```python
from pathlib import Path
import re
s = Path("note.md").read_text()
for name, body in re.findall(r"<!-- source: ([a-z0-9_.-]+) -->\n```[^\n]*\n(.*?)\n```", s, re.S):
    Path(name).write_text(body + "\n")
```

<!-- source: run-22-23.sh -->
```bash
#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
${CXX:-g++} -O3 -std=c++20 grouped-fast.cc -o grouped-fast
./grouped-fast 22 31 >score22.log & a=$!
./grouped-fast 23 33 >score23.log & b=$!
python3 -I verify-twowitnesses.py >witness-replay.log & c=$!
wait "$a";wait "$b";wait "$c"
grep -Fx 'scope 31 1563372 71451' score22.log
grep -Fx 'scope 33 3626149 190468' score23.log
for f in score22.log score23.log; do grep -Fx 'pairs [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]' "$f";done
diff -u <(printf '%s\n' '22 93 93' '23 100 100') witness-replay.log
cat witness-replay.log
```

<!-- source: grouped-fast.cc -->
```cpp
#include<bits/stdc++.h>
using namespace std;
using I=long long;
constexpr int M=24,K=12;
const I inf=I(1)<<55;
int N; I D;
array<I,M+1> W{};
using Shapes=vector<pair<string,I>>;
array<Shapes,M+1> S;
struct Node{int r,b;unsigned rm,bm;};
struct Desc{
 const string &s; int i=0,C=0;vector<Node>T;
 pair<int,unsigned> rec(){
  char ch=s[i++];if(ch=='x')return {1,0};
  assert(ch=='(');
  auto [r,rm]=rec();auto [b,bm]=rec();assert(s[i++]==')');
  if(r==1&&b==1)return{2,1U<<C++};
  T.push_back({r,b,rm,bm});return{r+b,rm|bm};
 }
};
using Row=array<I,K+1>;using Grid=array<Row,K+1>;
Grid solve(const string&s,unsigned& C,int cap){
 Desc d{s};auto [n,m]=d.rec();
 assert(n==N&&m==(1U<<d.C)-1&&d.i==(int)s.size());
 C=d.C;Grid out;for(auto&t:out)t.fill(inf);
 for(unsigned mask=0;mask<=m;mask++){
  const int common=popcount(mask),kmax=N/2-common;
  Row f;f.fill(inf);f[0]=0;
  for(auto [r,b,rm,bm]:d.T){
   const int rl=r-2*popcount(rm&mask),bl=b-2*popcount(bm&mask);
   const int cap0=min(rl,bl),c=r+b-gcd(r,b),unit=(rl==0?2:1)*(bl==0?2:1);
   Row t;t.fill(inf);
   for(int z=0;z<=min(cap0,kmax);z++){
    I q=z*D+unit*W[(c-z+unit-1)/unit];
    for(int j=z;j<=kmax;j++)t[j]=min(t[j],f[j-z]+q);
   }
   f=t;
  }
  for(int j=0;j<=kmax;j++)out[common][j]=min(out[common][j],f[j]+C*D);
 }
 return out;
}
int main(int argc,char**argv){
 assert(argc>=3);N=stoi(argv[1]);assert(2<=N&&N<=M);D=I(1)<<N;
 map<int,I> dist{{0,1}};
 for(int k=0;k<=N;k++){
  for(auto [s,c]:dist)W[k]+=abs(s)*c*(I(1)<<(N-k));
  map<int,I> nx;for(auto [s,c]:dist){nx[s+1]+=c;nx[s-1]+=c;}dist.swap(nx);
 }
 S[1]={{"x",0}};
 for(int n=2;n<=N;n++)for(int a=1;a<=n/2;a++){
  int b=n-a;I w=W[n-gcd(a,b)];
  for(size_t i=0;i<S[a].size();i++)
   for(size_t j=a==b?i:0;j<S[b].size();j++)
    S[n].push_back({"("+S[a][i].first+S[b][j].first+")",S[a][i].second+S[b][j].second+w});
 }
 for(int ac=2;ac<argc;ac++){
  const int cap=stoi(argv[ac]);
  array<vector<Grid>,K+1> G;
  unsigned count=0;
  for(const auto&[s,v]:S[N])if(v<=D*cap){
   unsigned C;auto grid=solve(s,C,cap);G[C].push_back(move(grid));++count;
  }
  cout<<"scope "<<cap<<" "<<S[N].size()<<" "<<count<<endl;
  array<I,K+1> minv,pairs{};minv.fill(inf);
  for(int L=0;L<=N/2;L++)for(int R=L;R<=N/2;R++){
   if(G[L].empty()||G[R].empty())continue;
   for(int j=0;j<=L;j++){
    I a=inf,b=inf,c=0,d=0;
    for(auto& t:G[L]){I v=t[j][R-j];a=min(a,v);c+=v<=cap*D;}
    for(auto& t:G[R]){I v=t[j][L-j];b=min(b,v);d+=v<=cap*D;}
    minv[j]=min(minv[j],max(a,b));pairs[j]+=(L==R?c*(c+1)/2:c*d);
   }
  }
  cout<<"minimum/256 [";
  for(int j=0;j<=N/2;j++){if(j)cout<<", ";if(minv[j]>=inf)cout<<"None";else cout<<minv[j]/(D/256);}
  cout<<"]\npairs [";
  for(int j=0;j<=N/2;j++){if(j)cout<<", ";cout<<pairs[j];}
  cout<<"]"<<endl;
 }
}
```

<!-- source: witness.py -->
```python
from ast import literal_eval
from itertools import combinations
L18='(((6,(12,11)),((16,9),10)),(((14,(17,3)),(0,(1,2))),((15,(13,4)),((5,7),8))))'
R18='(((((6,13),2),(3,(10,8))),((7,(11,14)),((0,9),15))),((4,(16,17)),((5,12),1)))'
L8='(((4,1),(7,6)),((5,2),(0,3)))'
R8='(((5,1),(0,6)),((4,3),(7,2)))'
def pair_map(s,n):
 nxt=0
 data={}
 def visit(t):
  nonlocal nxt
  if isinstance(t,int): return [t]
  a,b=(visit(u) for u in t);row=nxt;nxt+=1
  for x in a:
   for y in b:
    data[min(x,y),max(x,y)]=(row,1 if x<y else -1)
  return a+b
 assert sorted(visit(literal_eval(s)))==list(range(n))
 assert nxt==n-1 and set(data)==set(combinations(range(n),2))
 return data
def check(l,r,n):
 A=[[0]*(n-1) for _ in range(n-1)]
 B=pair_map(r,n)
 for p,(i,x) in pair_map(l,n).items():
  j,y=B[p]
  A[i][j]+=x*y
 b=[sum(c) for c in zip(*A)]
 best=sum(map(abs,b))
 prev=0
 for t in range(1,1<<(n-2)):
  g=t^(t>>1);i=(g^prev).bit_length()-1
  change=2 if g&(1<<i) else -2
  for j,v in enumerate(A[i]):b[j]-=change*v
  best=max(best,sum(map(abs,b)))
  prev=g
 assert (n*(n-1)//2-best)%2==0
 return (n*(n-1)//2-best)//2
for n,l,r,k in [(8,L8,R8,9),(18,L18,R18,62)]:
 x,y=check(l,r,n),check(r,l,n);assert x==y==k
 print(n,x,y)
```

<!-- source: verify-twowitnesses.py -->
```python
from pathlib import Path
exec(Path('witness.py').read_text().split('for n,l,r,k in ')[0])
assert check(L8,R8,8)==check(R8,L8,8)==9
for row in Path('twowitnesses.txt').read_text().splitlines():
 n,k,l,r=row.split();n,k=int(n),int(k)
 a,b=check(l,r,n),check(r,l,n)
 assert a==b==k
 print(n,a,b)
```

<!-- source: twowitnesses.txt -->
```text
22 93 ((((6,2),(15,9)),((((18,21),(7,20)),(17,16)),((5,4),(13,0)))),(((3,14),(1,19)),((12,11),(8,10)))) ((((((2,19),7),(12,13)),((3,5),(16,(9,10)))),21),(((1,18),(6,(4,8))),(((14,20),15),(0,(11,17)))))
23 100 ((((6,2),(15,9)),((((18,21),(7,20)),(17,16)),((5,(4,22)),(13,0)))),(((3,14),(1,19)),((12,11),(8,10)))) ((((((2,(19,22)),7),(12,13)),((3,5),(16,(9,10)))),21),(((1,18),(6,(4,8))),(((14,20),15),(0,(11,17)))))
```
