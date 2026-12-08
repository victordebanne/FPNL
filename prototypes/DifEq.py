import algebre as al


def identity(n):
    out = [[0 for i in range(n)]for j in range(n)]
    for i in range(n):
        out[i][i] = 1
    return out
        
def factorial(n):
    total = 1
    for i in range(1, n + 1):
        total *= i
    return total

def power_mat(A, k):
    total = identity(len(A))
    for i in range(k):
        total = al.mult(total, A)
    return total

def exp_mat(A, k = 5):
    total = [[0 for i in range(len(A))] for i in range(len(A))]
    for i in range(k):
        total = al.add_mat(total, al.scal_mat(1/factorial(i), power_mat(A, i)))
    return total
        
def compute_A(g, a, v):
    nV = al.norm(v)
    k = 1/nV ** 2
    aV2 = al.scal_vect(- a * nV, v)
    a = [al.add_vect(g, aV2)]
    A = al.mult(al.transposition(a), [v])
    A = al.mult(k, A)
    return A

def solve(A, v, h = 0.001):
    hA = al.scal_mat(h, A)
    exp = exp_mat(hA)
    print(al.mat_vect(exp, v))
    return al.mat_vect(exp, v)


g = [0,- 9.81]
v = [1, 1]
a = 0.1


for i in range(10):
    A = compute_A(g, a, v)
    v = solve(A, v)
    
    
    
    

