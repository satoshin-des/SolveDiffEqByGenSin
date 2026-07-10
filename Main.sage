PRINT_INFO = False

def solve_diff_eq_from_curve(eq: str):
    # Sets variables
    var('X Y t x epsilon')
    u = function('u')(x)
    
    # Inputs function
    F(X, Y) = eq
    
    if PRINT_INFO:
        print("The input equation:")
        show(F(X, Y) == 0)
        print("------------------------------------------")

    # Obtains f_C(x)
    Y_solutions = solve(F(X, Y) == 0, Y)
    f_C(X) = Y_solutions[1].rhs()

    # Construction of arcsin_C with integral
    arcsin_C = integral(1 / f_C(t), t, 0, x, hold=True)
    
    if PRINT_INFO:
        show(LatexExpr(r"\arcsin_C x\coloneqq") + latex(arcsin_C))

    # ========================================
    # Main theorem 2
    # ========================================
    # Compute partial differences of F(X, Y)
    dF_dX = diff(F, X)
    dF_dY = diff(F, Y)
    
    u_prime = diff(u, x)
    u_double_prime = diff(u, x, 2)

    dF_dX_sub = dF_dX(X=u, Y=u_prime)
    dF_dY_sub = dF_dY(X=u, Y=u_prime)

    # (∂F/∂X)*u' + (∂F/∂Y)*u'' = 0
    diff_eq_raw = dF_dX_sub * u_prime + dF_dY_sub * u_double_prime == 0

    # Solves for u''
    diff_eq_solved = solve(diff_eq_raw, u_double_prime)[0]

    # Simplifies as u''+...
    diff_eq_simplified = (u_double_prime - diff_eq_solved.rhs() == 0)
    
    return arcsin_C, diff_eq_simplified

arcsin_C, diff_eq = solve_diff_eq_from_curve("X^2 + Y^2 + epsilon * X^2 * Y^2 - 1")
   
show(LatexExpr(r"\text{A solution of }") + latex(diff_eq) + LatexExpr(r"\text{ is inverse function of}") + latex(arcsin_C))
    
