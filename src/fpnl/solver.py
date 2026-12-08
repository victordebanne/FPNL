import math as m
from .algebra import mult, transposition, norm2, scal_mat, matrixify, identity, trace

def compute_lambda(f_y_t, y_t):
    norm_2_y_t = norm2(y_t)
    f_y_t = matrixify(f_y_t)
    y_t = matrixify(y_t)
    y_t_t = transposition(y_t)
    return scal_mat((1 / norm_2_y_t), mult(f_y_t, y_t_t))

def fpnl(x, function):
    if function == "euler" : return 1 + x
    elif function == "exp" : return m.exp(x)
    elif function == "tanh": return 1 + m.tanh(x)
    elif function == "log" : 
        if x <= 0 : return 1 - m.log(- x + 1)
        else : return 1 + m.log(x + 1)

def g_function(h, A, function):
    l = trace(A)
    f_l = fpnl(l, function)
    f_0 = fpnl(0, function)
    return scal_mat(f_0, identity(len(A))) + scal_mat((f_l - f_0) / l, A)
     
def compute_y_t_h(edo, y_t, h, function):
    f_y_t = edo(y_t)
    l = compute_lambda(f_y_t, y_t)
    return g_function(h, l, function) * f_y_t












