import sympy as sp

PRINT_INFO = False

def solve_diff_eq_from_curve(eq: str):
    # Sets variables
    X = sp.var('X')
    Y = sp.var('Y')
    t = sp.var('t')
    x = sp.var('x')
    epsilon = sp.var('epsilon')
    u = sp.Function('u')(x)
    
    # Inputs function
    F = sp.simplify(sp.parse_expr(eq))
    
    if PRINT_INFO:
        print("The input equation:")
        sp.pprint(F)
        print("------------------------------------------")
    
    # Obtains f_C(x)
    Y_solutions = sp.solve(F, Y)
    f_C = Y_solutions[0]
    
    # Construction of arcsin_C with integral
    arcsin_C = sp.Integral(1 / f_C, (X, 0, x))
    
    if PRINT_INFO:
        print("arcsin_C(x)=")
        sp.pprint(arcsin_C)
    
    # =====================================
    # Main theorem 2
    # =====================================
    # Computes partial differences of F(X, Y)
    dF_dX = sp.diff(F, X)
    dF_dY = sp.diff(F, Y)
    
    du_dx = sp.diff(u, x)
    d2u_dx2 = sp.diff(u, (x, 2))
    
    dF_dX_sub = dF_dX.subs(X, u).subs(Y, du_dx)
    dF_dY_sub = dF_dY.subs(X, u).subs(Y, du_dx)
    
    # (∂F/∂X)*u' + (∂F/∂Y)*u'' = 0
    diff_eq_raw = dF_dX_sub * du_dx + dF_dY_sub * d2u_dx2
    
    # Solves for u''
    diff_eq_solved = sp.solve(diff_eq_raw, d2u_dx2)[0]
    
    # Simplifies as u''+...
    diff_eq_simplified = d2u_dx2 - diff_eq_solved
    
    return arcsin_C, diff_eq_simplified

arcsin_C, diff_eq = solve_diff_eq_from_curve("X**2 + Y**2 + epsilon * X**2 * Y**2 - 1")

print("A solution of")
sp.pprint(sp.Eq(diff_eq, 0))
print("is the inverse function of")
sp.pprint(arcsin_C)
