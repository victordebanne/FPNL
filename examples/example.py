from fpnl import fpnl, g_function, compute_lambda, compute_y_t_h

def my_edo(X):
    mu = 1
    y_1 = X[1]
    y_2 = mu*(1 - X[0]**2)*X[1] - X[0]
    return [y_1, y_2]

print(compute_y_t_h(my_edo, [5, 2], 0.2, "exp"))
    
