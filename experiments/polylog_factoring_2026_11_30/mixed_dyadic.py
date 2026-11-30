"""A quartic lift of the unit character on the unramified quadratic branch at 2."""

from itertools import product


def multiply(x, y):
    # (Z/8)[w]/(w^2+w+1), represented in the basis 1,w.
    a,b = x
    c,d = y
    return ((a*c-b*d) % 8, (a*d+b*c-b*d) % 8)


def negative_norm(x):
    a,b = x
    # For a unit x, (-1, x) in the quadratic local field is (-1, Norm(x)) over Q2.
    return int((a*a-a*b+b*b) % 4 == 3)


def quartic_table():
    units = [(a,b) for a,b in product(range(8),repeat=2) if a%2 or b%2]
    result = {}
    for x in units:
        square = multiply(x,x)
        value = 2*negative_norm(x)
        assert result.setdefault(square,value) == value
    for x in units:
        if x in result:
            continue
        coset = {multiply(x,y):(negative_norm(x)+v)%4 for y,v in result.items()}
        assert result.keys().isdisjoint(coset)
        result.update(coset)
    assert len(result) == 48
    assert all(value%2 == negative_norm(x) for x,value in result.items())
    return result


def quadratic_root(n, u, v):
    """Hensel lift the shifted root reducing to w in F4 for this polynomial."""
    for a,b in product(range(0,8,2),range(1,8,2)):
        x = (a,b)
        x2 = multiply(x,x)
        x3 = multiply(x,x2)
        if (x3[0]+u*x2[0]+v*a-n)%8 == 0 and (x3[1]+u*x2[1]+v*b)%8 == 0:
            return x
    raise ValueError('No quadratic branch root in the prescribed residue class.')


def row_weight_builder(n, m, coeff):
    _,c1,c2,L = coeff
    u, v = -(3*L*m+c2), 3*L*m*m+2*c2*m+c1
    if u%4 != 2 or v%4 != 2:
        return None
    assert L%8 == 1 and n%4 == 1
    d0,d1 = quadratic_root(n,u,v)
    table = quartic_table()
    def row_weight(a,b):
        # The image of a-b*theta is a-b*m+b*delta on this branch.
        return table[(a+b*(d0-m))%8, b*d1%8]
    return row_weight
