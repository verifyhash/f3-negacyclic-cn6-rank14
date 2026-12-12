# Standalone SageMath Verifier for F_3 Symmetric Bilinear Tensors
# Usage: sage verify_sage.sage

R.<x> = PolynomialRing(GF(3))

def load_tensor(path, d):
    U, V, W = [], [], []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith('#'):
                continue
            u, v, w = s.split()
            assert len(u) == d and len(v) == d and len(w) == d
            U.append([GF(3)(int(c)) for c in u])
            V.append([GF(3)(int(c)) for c in v])
            W.append([GF(3)(int(c)) for c in w])
    return U, V, W

def verify_poly_mod(path, d, expected_rank, mod_poly):
    U, V, W = load_tensor(path, d)
    assert len(U) == expected_rank
    assert U == V, "Expected symmetric U == V"
    S = R.quotient(mod_poly)
    for i in range(d):
        for j in range(d):
            prod = (x^i * x^j) % mod_poly
            exp = [prod[k] for k in range(d)]
            got = [sum(U[r][i] * V[r][j] * W[r][k] for r in range(expected_rank)) for k in range(d)]
            assert got == exp, f"Mismatch in {path} at ({i},{j}): {got} != {exp}"
    print(f"[SAGE PASS] {path}: dim={d}, symmetric rank={expected_rank} exact mod {mod_poly}")

verify_poly_mod("tensors/f3_cn6_sym_r14.txt", 6, 14, x^6 + 1)
verify_poly_mod("tensors/f3_q1_cube_sym_r14.txt", 6, 14, (x^2 + x + 2)^3)
verify_poly_mod("tensors/f3_q2_cube_sym_r14.txt", 6, 14, (x^2 + 2*x + 2)^3)
verify_poly_mod("tensors/f3_c12_sym_r24.txt", 12, 24, x^12 - 1)

# Verify F_9[t]/(t^3) over F_3 directly
U, V, W = load_tensor("tensors/f9_t3_sym_r14.txt", 6)
assert len(U) == 14 and U == V
F9.<i> = GF(3^2, modulus=x^2 + 1)
Pt.<t> = PolynomialRing(F9)
basis = [F9(1), i, t, i*t, t^2, i*t^2]
for p in range(6):
    for q in range(6):
        prod = (basis[p] * basis[q]) % (t^3)
        exp = []
        for deg in range(3):
            coeff = prod[deg]
            c_poly = coeff.polynomial()
            exp.extend([GF(3)(c_poly[0]), GF(3)(c_poly[1])])
        got = [sum(U[r][p] * V[r][q] * W[r][k] for r in range(14)) for k in range(6)]
        assert got == exp, f"Mismatch in f9_t3 at ({p},{q})"
print("[SAGE PASS] tensors/f9_t3_sym_r14.txt: dim=6, symmetric rank=14 exact for F_9[t]/(t^3)")
print("[VERIFY PASS] All 5 F_3 symmetric bilinear tensors verified in SageMath.")
