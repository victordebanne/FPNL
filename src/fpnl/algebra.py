def dot(u, v):
    total = 0
    for i in range(len(u)):
        total += u[i] * v[i]
    return total

def scal_mat(k, M):
    out = [[0 for i in range(len(M[0]))] for i in range(len(M))]
    for i in range(len(M)):
        for j in range(len(M[0])):
            out[i][j] = M[i][j] * k
    return out
    
def scal_vect(k, u):
    out = [0 for i in range(len(u))]
    for i in range(len(u)):
        out[i] = u[i] * k
    return out

def mat_vect(A, v):
    out = [0 for i in range(len(A))]
    for i in range(len(A)):
        for j in range(len(v)):
            out[i] += A[i][j] * v[j]
    return out
            
def mat_mat(A, B):
    out = [[0 for i in range(len(B[0]))] for i in range(len(A))]
    for i in range(len(A)):
        for j in range(len(B[0])):
            for k in range(len(A[0])):
                out[i][j] += A[i][k] * B[k][j]
    return out

def mult(A, B):
    #__________CAS SCALAIRE-MATRICE / SCALAIRE-VECTEUR__________#
    if type(A) != list:
        if type(B) != list : 
            return A * B
        elif type(B[0]) != list : 
            return scal_vect(A, B)
        else : 
            return scal_mat(A, B)
    elif type(B) != list:
        if type(A[0]) != list : 
            return scal_vect(B, A)
        else : 
            return scal_mat(B, A)
    #__________CAS MATRIC-MATRICE / MATRICE-VECTEUR__________#
    if type(A[0]) != list:
        if type(B) != list:
            if len(B) != len(A):
                raise ValueError("erreur dimension")
            else : 
                return dot(A, B)
        elif type(B) == list : 
            raise ValueError("erreur dimension")
    elif type(B[0]) == int:
        if len(B) != len(A[0]):
            raise ValueError("erreur dimension")
        else : 
            return mat_vect(A, B)
    else : 
        if len(B) != len(A[0]):
            raise ValueError("erreur dimension")
        else : 
            return mat_mat(A, B)
        
def create_matrix(i, j):
    return [[0 for k in range(j)] for k in range(i)]

def matrixify(*vectors):
    out = []
    for i in range(len(vectors)):
        out.append(vectors[i][:])
    return out

def fill_matrix(M, values):
    if type(M[0]) == list : 
        if len(values) != len(M)*len(M[0]):
            raise ValueError("erreur dimension")
        else : 
            k = 0
            for i in range(len(M)):
                for j in range(len(M[0])):
                    M[i][j] = values[k]
                    k += 1
    else : 
        if len(values) != len(M):
            raise ValueError("erreur dimension")
        else : 
            for i in range(len(M)):
                M[i] = values[i]
            
def display_matrix(M):
    for i in range(len(M)):
        print(M[i])
    print("")
        
def add_mat(A, B):
    out = [[0 for i in range(len(A[0]))] for i in range(len(A))]
    for i in range(len(A)):
        for j in range(len(A[0])):
            out[i][j] = A[i][j] + B[i][j]
    return out
            
def add_vect(u, v):
    out = [0 for i in range(len(u))]
    for i in range(len(u)):
        out[i] = u[i] + v[i]
    return out

def add(A, B):
    #_________CAS SCALAIRE / SCALAIRE__________#
    if type(A) != list:
        if type(B) != list:
            return A + B
        else : 
            raise ValueError("erreur dimension")
    #_________CAS MATRICE / VECTEUR__________#
    if type(A[0]) != list:
        if type(B[0]) == list:
            if len(B[0]) != len(A):
                raise ValueError("erreur dimension")
            else : 
                C = matrixify(A)
                return add_mat(C, B)
        else : 
            return add_vect(A, B)
    if type(B[0]) != list:
        if type(A[0]) == list:
            if len(A[0]) != len(B):
                raise ValueError("erreur dimension")
            else : 
                C = matrixify(B)
                return add_mat(A, C)
        else : 
            return add_vect(A, B)
     #_________CAS MATRICE / MATRICE__________#
    if len(A) != len(B):
        raise ValueError("erreur dimension")
    elif len(A[0]) != len(B[0]):
        raise ValueError("erreur dimension")
    else : 
        return add_mat(A, B)
        
def transposition(M):
    out = [[0 for i in range(len(M))] for i in range(len(M[0]))]
    if type(M[0]) != list : 
        return M
    else : 
        for i in range(len(M)):
            for j in range(len(M[0])):
                out[j][i] = M[i][j]
    return out

def vectorize(a, b):
    #__________CAS 1 DIMENSION__________#
    if  type(a) != list :
        if type(b) != list : 
            return b - a
        else : 
            if len(b) != 1:
                raise ValueError("erreur dimension")
            else : 
                return [b[0] - a]
    elif type(b) != list : 
        if type(a) != list : 
            return b - a
        else : 
            if len(a) != 1:
                raise ValueError("erreur dimension")
            else : 
                return [b - a[0]]
    #__________CAS N DIMENSIONS__________#
    else : 
        if len(b) != len(a):
            raise ValueError("erreur dimension")
        else :
            out = [0 for i in range(len(a))]
            for i in range(len(a)):
                out[i] = b[i] - a[i]
            return out
   
def norm(u):
    if type(u) != list : 
        return abs(u)
    else : 
        total = 0
        for i in range(len(u)):
            total += u[i] ** 2
        return total ** 0.5

def norm2(u):
    if type(u) != list : 
        return abs(u)
    else : 
        total = 0
        for i in range(len(u)):
            total += u[i] ** 2
        return total 

def identity(n):
    return [[(1 if i == j else 0) for j in range(n)] for i in range(n)]

def trace(A):
    total = 1
    for i in range(len(A)):
        total *= A[i][i]
    return total

