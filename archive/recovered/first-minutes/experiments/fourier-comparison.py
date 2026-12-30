import math
for n,t in [(5,10),(7,28),(11,88),(13,4524),(17,140692),(19,820496)]:
 r=t*math.exp(1.5)*n**(2*n-3)/math.factorial(n)**3
 print(n,t,r,n*(r-1),n*n*(r-1-2/n))
