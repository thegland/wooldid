* Targeted suite for the bootstrap tie rule at the fixed-metric rank site (wooldid_tietol): a draw
* statistic within 1e-12*|s| of the observed statistic s counts as equal to it. B5 calls the W
* kernel wooldid_bootqf (the subgroup-equality test's fixed-metric rank test), where
* nex = #(W_r >= W_obs - tol). The leg places one draw at the observed statistic exactly, one about
* 0.5e-12 of it below (inside the tolerance) and one about 2e-12 below (outside), beside separated
* draws. The width is written here as the literal 1e-12, never read from the ado, so a change to
* the constant moves the counts. No data leg: the statistic is recentred (W_r from b_r - b), so a
* replication that reproduces the observed data gives a statistic near 0, not near the observed
* one, and no fixture puts a draw within the tolerance of a nonzero observed statistic.
* Run from test/:  "<stata>" -e do test_bootties.do   -> expect BOOTTIES_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
do "../wooldidinstall/wooldid.ado"
global pf 0

cap program drop tfail
program define tfail
  dis as error `0'
  global pf = $pf + 1
end

local pf0 = $pf
* ================= B5: wooldid_bootqf ==========
* an identity constraint on two columns and the chain contrast on three (the subgroup-equality
* test's form). 18 separated draws, then 2*b0 (W_r = W_obs: the same operations),
* b0 + b0*(1 - 0.25e-12) (inside) and b0 + b0*(1 - 1e-12) (outside). n = 21; the predicted p
* counts the separated draws at or above W_obs plus the exact and inside ones
mata:
r = (1::18)
A5 = (sin(1.7*r) :* 1.3, cos(2.3*r) :* 0.9, sin(0.9*r) :* 0.7)
b5 = (0.7, -0.4, 0.25)
A5 = A5 \ 2*b5 \ b5 + b5*(1 - 0.25e-12) \ b5 + b5*(1 - 1e-12)
st_matrix("B5A", A5)
st_matrix("B5B", b5)
st_matrix("B5I", I(2))
st_matrix("B5C", (1, -1, 0 \ 0, 1, -1))
void b5_chk(string scalar cols, string scalar Cn, string scalar pfx)
{
  real colvector W
  real scalar Wo, tol, pre
  wooldid_bootqf("B5A", "B5B", cols, Cn, "qp", "qn", "qw", "B5W")
  W = st_matrix("B5W")
  Wo = strtoreal(st_local("qw"))
  tol = 1e-12*abs(Wo)
  pre = (W[19] == Wo) & (W[20] < Wo) & (W[20] >= Wo - tol) & (W[21] < Wo - tol) & (min(abs(W[1..18] :- Wo) :/ abs(Wo)) > 1e-6)
  st_numscalar(pfx + "pre", pre)
  st_numscalar(pfx + "want", (1 + sum(W[1..18] :>= Wo) + 2)/(21 + 1))
  st_numscalar(pfx + "got", strtoreal(st_local("qp")))
  st_numscalar(pfx + "n", strtoreal(st_local("qn")))
}
b5_chk("1 2", "B5I", "b5j_")
b5_chk("1 2 3", "B5C", "b5e_")
end
if b5j_pre != 1 | b5e_pre != 1 tfail "B5 FAIL: precondition (identity `=b5j_pre', equality `=b5e_pre')"
else {
  if b5j_n != 21 | reldif(b5j_got, b5j_want) > 1e-15 tfail "B5a FAIL: bootqf identity p=`=b5j_got' (want `=b5j_want': the inside draw counts, the outside one does not)"
  if b5e_n != 21 | reldif(b5e_got, b5e_want) > 1e-15 tfail "B5b FAIL: bootqf chain contrast p=`=b5e_got' (want `=b5e_want')"
}
if $pf == `pf0' dis as result "B5 PASS: bootqf counts a W_r within 1e-12*W_obs below it and not one 2e-12 below (identity and chain contrast)"

if $pf == 0 dis as result "BOOTTIES_ALL_PASS"
else dis as error "BOOTTIES_FAILS=$pf"
