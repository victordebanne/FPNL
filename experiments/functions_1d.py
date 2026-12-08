import math as m

def compute_lambda(y_t, edo):
    if edo == "frottement":
        g = 9.81
        a = 0.1
        return (g - a * y_t ** 2) / y_t
    
    elif edo == "logistique":
        r = 1.5
        K = 10
        return (r * y_t * (1 - y_t / K)) / y_t
    
    elif edo == "explosion":
        return (y_t ** 2) / y_t
    pass
    
def g(h, l, function):
    if function == "euler" : return 1 + h * l
    elif function == "exp" : return m.exp(h * l)
    elif function == "tanh": return 1 + m.tanh(h * l)
    elif function == "log" : 
        if l <= 0 : return 1 - m.log(- h * l + 1)
        else : return 1 + m.log(h * l + 1)
    elif function == "adaptative":
        k_max = 10
        k = k_max /(1 + abs(l))
        return 1 + k * m.tanh((h * l) / k)
    
def vrais(x, y_0, edo):
    if edo == "frottement":
        g = 9.81
        a = 0.1
        return m.sqrt(g/a) * m.tanh(m.sqrt(g * a) * x + m.atanh(y_0 * m.sqrt(a / g)))
    if edo == "logistique":
        r = 1.5
        K = 10
        return K / (1 + (K/y_0 - 1) * m.exp(-r * x))
    if edo == "explosion":
        return y_0 / (1 - y_0 * x)
    
def error_mean(X, ref):
    error = []
    for i in range(len(X)):
        error.append(abs(ref[i] - X[i]))
    return sum(error)/len(error)

def L1(X, ref, h):
    error = []
    for i in range(len(X)):
        error.append(abs(ref[i] - X[i]) * h)
    return sum(error)

def final(X, ref):
    return abs(ref[-1] - X[-1])

def display_error(X, ref, h, method, edo):
    print(edo, method, ", h =", h, ":")
    mean = error_mean(X, ref)
    L = L1(X, ref, h) 
    fin = final(X, ref)
    print("final : ", fin)
    print("error mean : ", mean)
    print("L1 : ", L)
    print("")
    
    return [method, fin, mean, L]
