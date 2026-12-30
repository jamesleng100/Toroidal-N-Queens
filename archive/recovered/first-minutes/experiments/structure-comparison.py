import math
for n in [5,7,11,13,17,19,23,25,29,31,35]:
 q=n**3*math.factorial(n)**3/(n**(2*n))*math.exp(-1.5)
 print(n,q)
