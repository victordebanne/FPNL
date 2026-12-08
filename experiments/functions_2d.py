import numpy as np

def my_g(h, A, function):
    l = np.trace(A)
    if function == "euler" : return 1 + h * A
    elif function == "exp" : return np.exp(h * A)
    elif function == "tanh": return 1 + np.tanh(h * A)
    elif function == "log" : 
        if l <= 0 : return 1 - np.log(- h * A + 1)
        else : return 1 + np.log(h * A + 1)
    elif function == "adaptative":
        k_max = 10
        k = k_max /(1 + abs(l))
        return 1 + k * np.tanh((h * A) / k)
    
def g(h, A, function):
    l = np.trace(A)
    n = A.shape[0]
    I = np.eye(n)
    if l == 0:
        return I + h * A
    if function == "euler":
        gval = 1 + h * l
    elif function == "exp":
        gval = np.exp(h * l)
    elif function == "tanh":
        gval = 1 + np.tanh(h * l)
    elif function == "log":
        gval = (1 - np.log(-h*l + 1)) if l <= 0 else (1 + np.log(h*l + 1))
    elif function == "adaptative":
        k_max = 10
        k = k_max / (1 + abs(l))
        gval = 1 + k * np.tanh((h*l) / k)
    phi = (gval - 1) / l
    return I + phi * A
    
def compute_lambda(y_t, edo):
    if edo == "frottement2D":
        g = np.array([0, 9.81])
        a = 0.1
        f_v = (g - a * np.linalg.norm(y_t) * y_t)
        return np.outer(f_v, y_t) / np.linalg.norm(y_t) ** 2
    elif edo == "VanderPol2D":
        mu = 2
        f_y_x = y_t[1]
        f_y_y = mu * (1 - y_t[0] ** 2) * y_t[1] - y_t[0]
        f_y = np.array([f_y_x, f_y_y])
        return np.outer(f_y, y_t) / np.linalg.norm(y_t) ** 2
    elif edo == "LotkaVolterra2D":
        alpha = 1
        beta = 0.5
        delta = 0.5
        gamma = 1
        f_y_x = alpha * y_t[0] - beta * y_t[0] * y_t[1]
        f_y_y = delta * y_t[0] * y_t[1] - gamma * y_t[1]
        f_y = np.array([f_y_x, f_y_y])
        return np.outer(f_y, y_t) / np.linalg.norm(y_t) ** 2
    
def RK4(y_t, h, edo):
    if edo == "frottement2D":
        g = np.array([0, 9.81])
        a = 0.1
        k1 = (g - a * np.linalg.norm(y_t) * y_t)
        k2 = (g - a * np.linalg.norm(y_t + h*k1/2) * (y_t + h*k1/2))
        k3 = (g - a * np.linalg.norm(y_t + h*k2/2) * (y_t + h*k2/2))
        k4 = (g - a * np.linalg.norm(y_t + h*k3) * (y_t + h*k3))
        return y_t + (h/6) * (k1 + 2 * k2 + 2 * k3 + k4)
    elif edo == "VanderPol2D":
        mu = 2
        def f(y):
            return np.array([y[1], mu*(1 - y[0]**2)*y[1] - y[0]])
        k1 = f(y_t)
        k2 = f(y_t + h*k1/2)
        k3 = f(y_t + h*k2/2)
        k4 = f(y_t + h*k3)
        return y_t + (h/6) * (k1 + 2*k2 + 2*k3 + k4)
        
    elif edo == "LotkaVolterra2D":
        alpha = 1
        beta = 0.5
        delta = 0.5
        gamma = 1
        def f(y):
            return np.array([alpha * y[0] - beta * y[0] * y[1], delta * y[0] * y[1] - gamma * y[1]])
        k1 = f(y_t)
        k2 = f(y_t + h*k1/2)
        k3 = f(y_t + h*k2/2)
        k4 = f(y_t + h*k3)
        return y_t + (h/6) * (k1 + 2*k2 + 2*k3 + k4)
    
def RK4_on_x(y_0, x, h, edo):
    current_x = 0
    y_t = y_0
    while current_x < x:
        y_t = RK4(y_t, h, edo)
        current_x += h
    return y_t
    
def error_mean(X, ref):
    error = []
    for i in range(len(X)):
        error.append(np.linalg.norm(ref[i] - X[i]))
    return sum(error)/len(error)

def L1(X, ref, h):
    error = []
    for i in range(len(X)):
        error.append(np.linalg.norm(ref[i] - X[i]) * h)
    return sum(error)

def final(X, ref):
    return np.linalg.norm(ref[-1] - X[-1])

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
