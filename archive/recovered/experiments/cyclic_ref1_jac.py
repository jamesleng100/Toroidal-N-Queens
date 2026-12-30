from random import Random
from sympy import I, Rational as R, Matrix, eye,zeros,diag,sqrt,simplify
rng=Random(23)
total=0
for d in range(1,4):
    T=eye(d).col_join(-I*eye(d))/sqrt(2)
    U=eye(d).row_join(I*eye(d)).col_join(eye(d).row_join(-I*eye(d)))/sqrt(2)
    assert U*U.H==eye(2*d)
    for rank in range(2*d+1):
        while True:
            M=Matrix(2*d,rank,[rng.randint(-4,4) for _ in range(2*d*rank)])
            if M.rank()==rank: break
        H=M*((M.T*M).inv())*M.T if rank else zeros(2*d)
        assert H.T==H and H*H==H
        G=M*M.T
        for eps in [R(1,17),R(1,2),R(19,20)]:
            c=1/eps-1
            B=diag(eye(d),eps*eye(d))
            T0=U*sqrt(2)
            real_jer=T0[:d,:].col_join(T0[d:,:]*(eps*eye(2*d)+(1-eps)*H))
            J_direct=simplify(real_jer.det()/T0.det())
            J_bound=(eps**d)*(eye(2*d)+c*H).det()
            J_formula=simplify(eps**d*(eye(d)+c*(T.H*H*T).conjugate()).det())
            assert J_bound==eps**(d-rank) and J_direct==J_formula
            assert 0<J_direct<=min(1,J_bound)
            smooth_jer=B*T0+T0*G
            J_smooth=simplify(smooth_jer.det()/T0.det())
            assert J_smooth==simplify((B+U*G*U.H).det())
            assert J_smooth>=eps**d and J_smooth<=eps**d*(1+G.trace()/(2*d*eps))**(2*d)
            total+=1
print(total,'exact tests per contour')
