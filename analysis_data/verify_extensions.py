"""Check exact examples and recovered joint counts.
Run from any directory; only numpy is required. No AC solver is invoked.
"""
from fractions import Fraction as F
from pathlib import Path
import csv, json, math
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
# exact rational two-agent example and all corners of certified boxes
h,e,b,g=F(4,5),F(1,5),F(1,10),F(7,5)
a=1-h*e; k=g*g; dstar=h*b/(h*k-1)
assert dstar==F(10,71)
assert a-h*(g+b)==-F(9,25) and h*(g-b)-1==F(1,25)
assert F(1,25)/h==F(1,20)
assert (1-1/g)/2==F(1,7)
assert b/(k-e)==F(5,88)
# sharp feasible ranges of joint counts from the published margins, with nested compliance
poss=[]
for settled_all in range(15):
    for settled_monitor_only in range(11):
        settled_neither=38-settled_all-settled_monitor_only
        if 0<=settled_neither<=24:
            poss.append((settled_all,settled_monitor_only,settled_neither))
assert poss
ranges=[(min(r[i] for r in poss),max(r[i] for r in poss)) for i in range(3)]
assert ranges==[(4,14),(0,10),(14,24)]
print('Exact two-agent margins: PASS; zero basin radius 5/88; corner capture radius 1/7 (strict).')
print('Feasible settled-row ranges:',ranges)
# The recovered exact table is checked against the earlier sharp marginal bounds.
with (ROOT/'record_audit'/'baseline_joint_counts.csv').open() as f:
    observed=list(csv.reader(f))[1:]
assert [list(map(int,row[1:])) for row in observed]==[[10,8,20],[4,2,4]]
assert (10,8,20) in poss
print('Recovered exact joint table: PASS')
# Additional exact map checks for full-state capture, including nonsynchronized
# perturbations and the strictly saturated but noncapped branch of the theorem.
from itertools import product

def fmap(x,n,h,dc=None,stress_error=None):
    g=F(7,5); c0=(g-1)/(n-1)
    H=[[F(1) if i==j else c0 for j in range(n)] for i in range(n)]
    d=[x[i]-x[n+i] for i in range(n)]
    u=[max(-F(1),min(F(1),-sum(H[i][j]*d[i] for i in range(n)))) for j in range(n)]
    e=[sum(H[i][j]*u[j] for j in range(n))+(stress_error[i] if stress_error else 0) for i in range(n)]
    return tuple(max(F(0),min(F(1),(1-h*F(1,5))*x[i]+h*((e[i] if i<n else -e[i-n])-F(1,10)))) for i in range(2*n))
A=(F(1),F(1),F(0),F(0)); B=(F(0),F(0),F(1),F(1))
for phase,target in [(A,B),(B,A)]:
    for mask in product([0,1],repeat=4):
        x=tuple(v+(F(7,50) if v==0 else -F(7,50))*m for v,m in zip(phase,mask))
        assert fmap(x,2,F(4,5))==target
    for error in product([-F(49,1000),F(49,1000)],repeat=2):
        assert fmap(phase,2,F(4,5),stress_error=error)==target
for n in [2,3,5]:
    for h in [F(13,20),F(4,5)]:
        amp=min(F(1),h*F(13,10)); A=(amp,)*n+(F(0),)*n; B=(F(0),)*n+(amp,)*n
        for phase,target in [(A,B),(B,A)]:
            assert fmap(phase,n,h)==target
            for i in range(2*n):
                x=list(phase);x[i]=max(F(0),min(F(1),x[i]+(F(1,1000) if x[i]==0 else -F(1,1000))))
                assert fmap(fmap(tuple(x),n,h),n,h)==phase
print('Exact corner-box vertices, stress-error extremes, and nonsynchronized capture checks: PASS.')
