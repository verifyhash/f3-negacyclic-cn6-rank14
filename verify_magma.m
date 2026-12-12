// Standalone Magma Verifier for F_3 Symmetric Bilinear Tensors
// Usage: magma verify_magma.m

F3 := GF(3);
P<x> := PolynomialRing(F3);

procedure VerifyPolyMod(fname, d, expected_rank, mod_poly)
    lines := Split(Read(fname), "\n");
    U := []; V := []; W := [];
    for line in lines do
        if #line eq 0 or line[1] eq "#" then
            continue;
        end if;
        parts := Split(line, " ");
        assert #parts eq 3;
        Append(~U, [F3!StringToInteger(parts[1][k]) : k in [1..d]]);
        Append(~V, [F3!StringToInteger(parts[2][k]) : k in [1..d]]);
        Append(~W, [F3!StringToInteger(parts[3][k]) : k in [1..d]]);
    end for;
    assert #U eq expected_rank;
    assert U eq V;
    for i in [0..d-1] do
        for j in [0..d-1] do
            prod := (x^i * x^j) mod mod_poly;
            for k in [0..d-1] do
                got := &+[U[r][i+1] * V[r][j+1] * W[r][k+1] : r in [1..expected_rank]];
                assert got eq Coefficient(prod, k);
            end for;
        end for;
    end for;
    printf "[MAGMA PASS] %o: dim=%o, symmetric rank=%o exact mod %o\n", fname, d, expected_rank, mod_poly;
end procedure;

VerifyPolyMod("tensors/f3_cn6_sym_r14.txt", 6, 14, x^6 + 1);
VerifyPolyMod("tensors/f3_q1_cube_sym_r14.txt", 6, 14, (x^2 + x + 2)^3);
VerifyPolyMod("tensors/f3_q2_cube_sym_r14.txt", 6, 14, (x^2 + 2*x + 2)^3);
VerifyPolyMod("tensors/f3_c12_sym_r24.txt", 12, 24, x^12 - 1);
print "[VERIFY PASS] All polynomial-quotient F_3 symmetric bilinear tensors verified in Magma.";
quit;
