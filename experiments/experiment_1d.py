from functions_1d import compute_lambda, g, vrais, error_mean, L1, final, display_error
import matplotlib.pyplot as plt

#--------------------EXPERIMENT--------------------

def run_experiment(edo, y_0, h):

    y_euler = y_0 
    y_exp = y_0 
    y_tanh = y_0 
    y_log = y_0 
    y_adaptative = y_0 
    y_vrai = y_0 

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

h = 0.1

#FROTTEMENT 1D
edo = "frottement"
y_0 = 1
run_experiment(edo, y_0, h)

#LOGISTIQUE 1D
edo = "logistique"
y_0 = 1
run_experiment(edo, y_0, h)

#EXPLOSION 1D
edo = "explosion"
y_0 = 0.5
run_experiment(edo, y_0, h)
