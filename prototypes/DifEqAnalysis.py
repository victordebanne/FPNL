"""
Méthode fonction de propagation en dimension 1
"""


import math as m
import matplotlib.pyplot as plt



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
    
#--------------------FROTTEMENT 1D--------------------

#-----paramètres-----

edo = "frottement"

y_0 = 1
y_euler = y_0 
y_exp = y_0 
y_tanh = y_0 
y_log = y_0 
y_adaptative = y_0 
y_vrai = y_0 
h = 0.1

#-----erreur-----

Y_euler = [y_euler]
Y_exp = [y_exp]
Y_tanh = [y_tanh]
Y_log = [y_log]
Y_adaptative = [y_adaptative]
Y_vrai = [y_vrai]

for x in range(25):
    l_euler = compute_lambda(y_euler, edo)
    y_euler = g(h, l_euler, "euler") * y_euler
    Y_euler.append(y_euler)
    
    l_exp = compute_lambda(y_exp, edo)
    y_exp = g(h, l_exp, "exp") * y_exp
    Y_exp.append(y_exp)
    
    l_tanh = compute_lambda(y_tanh, edo)
    y_tanh = g(h, l_tanh, "tanh") * y_tanh
    Y_tanh.append(y_tanh)
    
    l_log = compute_lambda(y_log, edo)
    y_log = g(h, l_log, "log") * y_log
    Y_log.append(y_log)
    
    l_adaptative = compute_lambda(y_adaptative, edo)
    y_adaptative = g(h, l_adaptative, "adaptative") * y_adaptative
    Y_adaptative.append(y_adaptative)
    
    y_vrai = vrais((x+1) * h, y_0, edo)
    Y_vrai.append(y_vrai)
    
X = list(range(len(Y_euler)))
plt.plot(X, Y_euler, color = "red", label = "euler")
plt.plot(X, Y_exp, color = "blue", label = "exp")
plt.plot(X, Y_tanh, color = "yellow", label = "tanh")
plt.plot(X, Y_log, color = "black", label = "log")
plt.plot(X, Y_adaptative, color = "green", label = "adaptative")
plt.plot(X, Y_vrai, color = "pink", label = "analytic")
plt.title(edo)
plt.legend()
plt.show()

err_euler = display_error(Y_euler, Y_vrai, h, "euler", edo)
err_exp = display_error(Y_exp, Y_vrai, h, "exp", edo)
err_tanh = display_error(Y_tanh, Y_vrai, h, "tanh", edo)
err_log = display_error(Y_log, Y_vrai, h, "log", edo)
err_adaptative = display_error(Y_adaptative, Y_vrai, h, "adaptative", edo)
plt.figure(figsize=(8, 3))
plt.table(cellText = [err_euler, err_exp, err_tanh, err_log, err_adaptative], colLabels = ["Methode", "err finale", "err mean", "err L1"], loc="upper center")
plt.axis("off")
plt.show()

#--------------------LOGISTIQUE 1D--------------------

#-----paramètres-----

edo = "logistique"

y_0 = 1
y_euler = y_0 
y_exp = y_0 
y_tanh = y_0 
y_log = y_0 
y_adaptative = y_0 
y_vrai = y_0 
h = 0.4

#-----erreur-----

Y_euler = [y_euler]
Y_exp = [y_exp]
Y_tanh = [y_tanh]
Y_log = [y_log]
Y_adaptative = [y_adaptative]
Y_vrai = [y_vrai]

for x in range(25):
    l_euler = compute_lambda(y_euler, edo)
    y_euler = g(h, l_euler, "euler") * y_euler
    Y_euler.append(y_euler)
    
    l_exp = compute_lambda(y_exp, edo)
    y_exp = g(h, l_exp, "exp") * y_exp
    Y_exp.append(y_exp)
    
    l_tanh = compute_lambda(y_tanh, edo)
    y_tanh = g(h, l_tanh, "tanh") * y_tanh
    Y_tanh.append(y_tanh)
    
    l_log = compute_lambda(y_log, edo)
    y_log = g(h, l_log, "log") * y_log
    Y_log.append(y_log)
    
    l_adaptative = compute_lambda(y_adaptative, edo)
    y_adaptative = g(h, l_adaptative, "adaptative") * y_adaptative
    Y_adaptative.append(y_adaptative)
    
    y_vrai = vrais((x+1) * h, y_0, edo)
    Y_vrai.append(y_vrai)
    
X = list(range(len(Y_euler)))
plt.plot(X, Y_euler, color = "red", label = "euler")
plt.plot(X, Y_exp, color = "blue", label = "exp")
plt.plot(X, Y_tanh, color = "yellow", label = "tanh")
plt.plot(X, Y_log, color = "black", label = "log")
plt.plot(X, Y_adaptative, color = "green", label = "adaptative")
plt.plot(X, Y_vrai, color = "pink", label = "analytic")
plt.title(edo)
plt.legend()
plt.show()

err_euler = display_error(Y_euler, Y_vrai, h, "euler", edo)
err_exp = display_error(Y_exp, Y_vrai, h, "exp", edo)
err_tanh = display_error(Y_tanh, Y_vrai, h, "tanh", edo)
err_log = display_error(Y_log, Y_vrai, h, "log", edo)
err_adaptative = display_error(Y_adaptative, Y_vrai, h, "adaptative", edo)
plt.figure(figsize=(8, 3))
plt.table(cellText = [err_euler, err_exp, err_tanh, err_log, err_adaptative], colLabels = ["Methode", "err finale", "err mean", "err L1"], loc="upper center")
plt.axis("off")
plt.show()

#--------------------EXPLOSION 1D--------------------

#-----paramètres-----

edo = "explosion"

y_0 = 0.5
y_euler = y_0 
y_exp = y_0 
y_tanh = y_0 
y_log = y_0 
y_adaptative = y_0 
y_vrai = y_0 
h = 0.15

#-----erreur-----

Y_euler = [y_euler]
Y_exp = [y_exp]
Y_tanh = [y_tanh]
Y_log = [y_log]
Y_adaptative = [y_adaptative]
Y_vrai = [y_vrai]

for x in range(10):
    l_euler = compute_lambda(y_euler, edo)
    y_euler = g(h, l_euler, "euler") * y_euler
    Y_euler.append(y_euler)
    
    l_exp = compute_lambda(y_exp, edo)
    y_exp = g(h, l_exp, "exp") * y_exp
    Y_exp.append(y_exp)
    
    l_tanh = compute_lambda(y_tanh, edo)
    y_tanh = g(h, l_tanh, "tanh") * y_tanh
    Y_tanh.append(y_tanh)
    
    l_log = compute_lambda(y_log, edo)
    y_log = g(h, l_log, "log") * y_log
    Y_log.append(y_log)
    
    l_adaptative = compute_lambda(y_adaptative, edo)
    y_adaptative = g(h, l_adaptative, "adaptative") * y_adaptative
    Y_adaptative.append(y_adaptative)
    
    y_vrai = vrais((x+1) * h, y_0, edo)
    Y_vrai.append(y_vrai)
    
X = list(range(len(Y_euler)))
plt.plot(X, Y_euler, color = "red", label = "euler")
plt.plot(X, Y_exp, color = "blue", label = "exp")
plt.plot(X, Y_tanh, color = "yellow", label = "tanh")
plt.plot(X, Y_log, color = "black", label = "log")
plt.plot(X, Y_adaptative, color = "green", label = "adaptative")
plt.plot(X, Y_vrai, color = "pink", label = "analytic")
plt.title(edo)
plt.legend()
plt.show()

err_euler = display_error(Y_euler, Y_vrai, h, "euler", edo)
err_exp = display_error(Y_exp, Y_vrai, h, "exp", edo)
err_tanh = display_error(Y_tanh, Y_vrai, h, "tanh", edo)
err_log = display_error(Y_log, Y_vrai, h, "log", edo)
err_adaptative = display_error(Y_adaptative, Y_vrai, h, "adaptative", edo)
plt.figure(figsize=(8, 3))
plt.table(cellText = [err_euler, err_exp, err_tanh, err_log, err_adaptative], colLabels = ["Methode", "err finale", "err mean", "err L1"], loc="upper center")
plt.axis("off")
plt.show()
    


