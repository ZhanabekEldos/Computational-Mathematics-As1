import math
import cmath
# 1. Bisection Method
def bisection(f, a, b, tol=1e-6, max_iter=100):
    if f(a) * f(b) >= 0:
        raise ValueError("f(a) and f(b) must have opposite signs")

    for i in range(max_iter):
        c = (a + b) / 2
        if abs(f(c)) < tol or (b - a) / 2 < tol:
            return c
        if f(a) * f(c) < 0:
            b = c
        else:
            a = c
    return c


# 2. Fixed-Point Iteration
def fixed_point(g, x0, tol=1e-6, max_iter=100):
    x = x0
    for i in range(max_iter):
        x_next = g(x)
        if abs(x_next - x) < tol:
            return x_next
        x = x_next
    return x


# 3. Newton-Raphson Method
def newton_raphson(f, df, x0, tol=1e-6, max_iter=100):
    x = x0
    for i in range(max_iter):
        if df(x) == 0:
            raise ValueError("Derivative is zero")
        x_next = x - f(x) / df(x)
        if abs(x_next - x) < tol:
            return x_next
        x = x_next
    return x


# 4. Secant Method
def secant(f, x0, x1, tol=1e-6, max_iter=100):
    for i in range(max_iter):
        if f(x1) - f(x0) == 0:
            raise ValueError("Division by zero")
        x2 = x1 - f(x1) * (x1 - x0) / (f(x1) - f(x0))
        if abs(x2 - x1) < tol:
            return x2
        x0, x1 = x1, x2
    return x1


# 5. False Position (Regula Falsi)
def false_position(f, a, b, tol=1e-6, max_iter=100):
    if f(a) * f(b) >= 0:
        raise ValueError("f(a) and f(b) must have opposite signs")

    for i in range(max_iter):
        c = (a * f(b) - b * f(a)) / (f(b) - f(a))
        if abs(f(c)) < tol:
            return c
        if f(a) * f(c) < 0:
            b = c
        else:
            a = c
    return c


# 6. Muller's Method
def muller(f, x0, x1, x2, tol=1e-6, max_iter=100):
    for i in range(max_iter):
        h1 = x1 - x0
        h2 = x2 - x1
        d1 = (f(x1) - f(x0)) / h1
        d2 = (f(x2) - f(x1)) / h2
        d = (d2 - d1) / (h2 + h1)

        b = d2 + h2 * d
        D = cmath.sqrt(b**2 - 4 * f(x2) * d)

        if abs(b - D) < abs(b + D):
            E = b + D
        else:
            E = b - D

        h = -2 * f(x2) / E
        x3 = x2 + h

        if abs(h) < tol:
            return x3

        x0, x1, x2 = x1, x2, x3

    return x2


def f(x):
    return x**3 - x - 2

def df(x):
    return 3*x**2 - 1

print("Bisection:", bisection(f, 1, 2))
print("Newton:", newton_raphson(f, df, 1.5))
print("Secant:", secant(f, 1, 2))
print("False Position:", false_position(f, 1, 2))

# Fixed point: x = (x + 2)^(1/3)
def g(x):
    return (x + 2)**(1/3)

print("Fixed Point:", fixed_point(g, 1.5))

print("Muller:", muller(f, 0, 1, 2))
