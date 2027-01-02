<a id="schubmult.mult._classical_double_pieri"></a>

# schubmult.mult.\_classical\_double\_pieri

Double B/C/D multiplication by factorial Pieri operators.

Write x for the flag variables. Type A Cauchy splitting on the right of
the IMN factorization gives, over length-additive v = a b with b unsigned,

    X_v(x;z) = sum X_a(z;z) S_b(x;z).

Only the flag variables are specialized in X_a(z;z); its auxiliary P/Q
alphabet remains free. Its P/Q coefficients are scalars in z. On S_b
use the Leibniz v-paths: an edge of length j from a column of height k
acts by the factorial elementary E_{k-j}(x_1,...,x_k | call_zvars(...)).
The z coefficients of X_a(z;z) are outside that action.

For the auxiliary part let R_p denote an ordinary Q row in C or P row
in B/D, and F_p the corresponding factorial row. Newton interpolation
inverts F_s = sum_{j=0}^{s-1} (-1)^j e_j(z_1,...,z_{s-1+delta}) R_{s-j}:

    R_p = sum_{s=1}^p h_{p-s}(z_1,...,z_{s+delta}) F_s,

where delta=1 at the D spinor node and 0 in B/C. Substitution in the
ordinary P/Q Pfaffian is a representation in products of factorial Pieri
vehicles. Explicitly, in a finite flag containing the term, the C row
is E_s(-x_1,...,-x_n,-z_1,...,-z_{s-1} | -y_1,...,-y_n), and the B row
is half of it. For twice the D row append -z_s to the variables and 0
to the shifts, and subtract e_s(-z_1,...,-z_s). This follows from
Q(t) = prod(1-x_i t)/prod(1-y_i t) on the flag. The row action evaluates
these lifts stably by triple Pieri, without choosing n. The full
decomposition is signed.

<a id="schubmult.mult._classical_double_pieri.pieri_product"></a>

#### pieri\_product

```python
@lru_cache(maxsize=128)
def pieri_product(u, v, y, z, typ)
```

X_u(x;y) X_v(x;z), in the y basis; y and z are explicit alphabets.

