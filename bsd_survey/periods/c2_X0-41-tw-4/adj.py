from fractions import Fraction as Fr
mults=[2,2,2,2,2,1,1,2,1,2,1,1,2,1,1,1,2]
E=[(2,6),(2,7),(1,8),(2,8),(3,9),(1,10),(3,10),(3,11),(4,12),(1,13),(4,13),(4,14),(5,15),(5,16),(1,17),(5,17)]
n=17
M=[[0]*n for _ in range(n)]
for a,b in E: M[a-1][b-1]=M[b-1][a-1]=1
for i in range(n): M[i][i]=-sum(M[i][j]*mults[j] for j in range(n) if j!=i)//mults[i]
K=[-M[i][i]-2 for i in range(n)]
def solve(H):
    # unknowns n_2..n_17 (n_1=0); equations for Gamma=2..17 (drop Gamma 1, dependent)
    idx=list(range(1,n))
    A=[[Fr(M[g][j]) for j in idx]+[Fr(K[g]-H.get(g+1,0))] for g in idx]
    m=len(idx)
    for c in range(m):
        p=next(r for r in range(c,m) if A[r][c]!=0); A[c],A[p]=A[p],A[c]
        for r in range(m):
            if r!=c and A[r][c]!=0:
                f=A[r][c]/A[c][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    sol={1:Fr(0)}
    for c in range(m): sol[idx[c]+1]=A[c][m]/A[c][c]
    # check equation for Gamma 1
    g=0; lhs=sum(M[g][j]*sol[j+1] for j in range(n)); assert lhs==K[g]-H.get(1,0)
    return sol
cases={
 "(x^2-1)": {14:2,12:2},
 "(x-w)(x-w^2)=x^2+x+1": {11:2,7:2},
 "(x-1)(x-w)": {14:2,11:2},
 "(x+1)(x-w)": {12:2,11:2},
 "(x-1)(x-w^2)": {14:2,7:2},
}
for name,H in cases.items():
    s=solve(H)
    print(name, [str(s[i]) for i in range(1,n+1)], "min n:",min(s.values()), " min(n-m):", min(s[i]-mults[i-1] for i in s))
