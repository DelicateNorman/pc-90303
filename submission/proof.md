# Adaptive GHZ distillation on dephased Bell networks

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90303 / Partial solution / 18 December 2026

## 1. The triangle result

Let $\Phi_z$ denote the projector onto
$(|00\rangle+(-1)^z|11\rangle)/\sqrt2$.
On each edge of a triangle put $n$ independent copies of
$\sigma_p=(1-p)\Phi_0+p\Phi_1$, independently across edges.
We want $m$ copies of the standard three-party GHZ state with
vanishing trace norm error on the entire output [1]. Use base
two logarithms and let $F$ be **squared** fidelity: the
expectation of the target projector in the output.

Consider finite adaptive LOCC protocols with the following
local operations, called the **base class** here:

- append $|0\rangle,|+\rangle$ ancillas; use CNOT, permutations
  of wires and Pauli gates;
- measure individual qubits in $X$ or $Z$, and discard systems;
- use unrestricted classical processing, communication, randomness
  and feedback, including outcome-dependent circuits and routing.

This allows local quantum memory and gates across edges and
copies. Parity measurements in either basis can use ancillas.
This is a CSS-type restriction, **not** the whole Clifford group.

**Theorem 1.** The exact asymptotic rate in this class is
$$
                   \frac32[1-h_2(p)].                         \tag{1}
$$
The same holds with additional arbitrary local unitary gates
of total arity $o(n)$ on each path, uniformly over paths.
More precisely, for every $1<\alpha\le2$,
$$
 F\le 2^{-\frac{\alpha-1}{\alpha}
                   [2(m-b)-3n(1-H_\alpha(p))]},              \tag{2}
$$
where $H_\alpha(p)=\log((1-p)^\alpha+p^\alpha)/(1-\alpha)$,
$h_2$ is binary Shannon entropy, and $b=0$ for the base class.
One may take $b=2$ times the maximum total additional arity,
or use the finer charge in §7 (one per Hadamard).
Above (1), fidelity decays exponentially for sublinear charge.
For even $n$ and $m\ge3n/2$, §9 shows (2) at $\alpha=2$
is **exact** for the base class.

This is a converse for a restricted but adaptive class. We
do **not** decide whether unrestricted LOCC can beat (1).

\newpage

## 2. The network bound

Take a fixed finite graph with at least two vertices and
$n_e$ independent Bell pairs on edge $e$, each with independent
phase bit of bias $p_e$ (probability of one). The target is
$m$ GHZ states shared by **all** vertices. For any partition
into $q\ge2$ groups, write $L$ for the crossing edges and
$N=\sum_{e\in L}n_e$. Put
$$
        \theta=\frac{q-2}{q-1},\qquad
        \mathcal Z=\prod_{e\in L}\mathbb F_2^{n_e}.
$$

Let $f_z$ denote the protocol fidelity when crossing phase
labels are fixed at $z\in\mathcal Z$. Internal resources keep
their usual law. For purposes of the converse merge the
vertices of each group. Internal edges are locally preparable
with free gates and private coins. By local CNOTs within each
group the GHZ target can be compressed to one register per
group plus zeros. Discarding the extra registers can only
increase the target overlap. It thus suffices to prove the
bounds with these $q$ parties, only crossing pairs as input,
and target
$$
         |\Gamma\rangle=2^{-m/2}\sum_{x\in\mathbb F_2^m}
                                         |x\rangle^{\otimes q}.
$$

**Theorem 2.** For any product law $R(z)=\prod_{e\in L}R_e(z_e)$,
allowing arbitrary dependence within each edge,
$$
                \sum_{z\in\mathcal Z}R(z)^\theta f_z
                      \le 2^{N/(q-1)-m+b}.                    \tag{3}
$$
For $q=2$ use weight one everywhere. In particular, for
$1<\alpha\le1/\theta$ (all finite $\alpha>1$ for $q=2$),
$$
 F\le 2^{-\frac{\alpha-1}{\alpha}
             [(q-1)(m-b)-\sum_{e\in L}n_e(1-H_\alpha(p_e))]} . \tag{4}
$$

When $n_e/n\to a_e$ and $b=o(n)$, the exact rate per $n$
with an exponential strong converse is
$$
              \min_{\text{partitions}}\frac1{q-1}
                      \sum_{e\in L}a_e(1-h_2(p_e)).            \tag{5}
$$
In particular the three singleton groups give (2), while
two-group cuts give the larger rate bound $2(1-h_2(p))$
in the equal triangle.

\newpage

## 3. Following an adaptive circuit

We first prove (3) for the base class. Resolve the inputs into
pure phase labels. The analysis will work for **any** prior
$Q$ on those labels, even a correlated one. This freedom
converts an entropy calculation into a fidelity bound.

For each initial label, at any reached history the remaining
pure state has form, up to global phase,
$$
 2^{-D/2}\sum_{x\in V}(-1)^{Z(x)}
               \bigotimes_{i=1}^q |B_i x+c_i\rangle .          \tag{6}
$$
Here $V$ is a binary vector space of dimension $D$. The stack
of the linear maps $B_i$ is injective. The maps and offsets
are fixed by the circuit and history. Only the sign character
$Z\in V^*$ can still depend on the unknown input label.
Let $U_i\subset V^*$ be the row space of $B_i$, of dimension
$d_i$. Together these spaces span $V^*$. Initially $V$ has
one coordinate per crossing pair, copied to both endpoints,
and $Z(x)=z\cdot x$.

The representation is preserved by local invertible affine
maps on computational strings, and Pauli phases translate $Z$.
Appending a zero adds a zero row. Appending $|+\rangle$ adds
a fresh coordinate seen only at its owner, with zero phase
coefficient. A discard may be refined into a destructive $Z$
measurement whose result is ignored. A nondestructive single
qubit measurement may be replaced by a destructive measurement
and preparation of the observed eigenstate. These refinements
preserve the unconditioned output. We use $Z$ for a character
in formulas and $Z$ measurement for the computational basis.

**Computational measurement.** For a measured row $u$ at
party $i$, if $u=0$ its value is fixed. Otherwise the result
is a fair bit for each input label. Fixing the result restricts
$x$ to a translate of $\ker u$. Recenter there; the dual
space becomes $V^*/\langle u\rangle$, the new row spaces are
the quotient images of the old ones, and the character is
its quotient image. The measured row is removed. Injectivity
on the new label space follows since that row was fixed.

**Hadamard-basis measurement.** Delete the measured row $u$
and let $U_i'$ be the remaining local span. Put
$W=U_i'+\sum_{j\ne i}U_j$. There are two cases.

\newpage

1. If $W=V^*$, the remaining string still distinguishes every
   $x$. Each outcome $a$ is fair and replaces $Z$ by $Z+au$
   (the row offset contributes only a global sign).
2. Otherwise $W$ has codimension one and $V^*=W\oplus\langle u\rangle$.
   Write $Z=Z'+Bu$ with $Z'\in W$ and $B$ a bit.
   The new outcome is exactly $B$. Indeed projection onto
   the $X$ eigenstate with sign $(-1)^a$ sums the two
   amplitudes in each fiber of the remaining string, with
   character $Z+au$. They cancel for $a\ne B$ and add for
   $a=B$. Use the quotient of $V$ by the annihilator of $W$
   for the new labels; its dual is $W$ and its character $Z'$.
   This also proves (6) in the new coordinates.

**Fixing fair randomness.** Sample classical coins and an
independent fair tape in advance. Whenever a fair outcome as
classified above occurs, use the next tape bit. Other outcomes
are computed as prescribed by the label and history. This is
a description of the branch law, not an implementation with
access to hidden phase labels. For every fixed input label it
gives exactly the circuit's outcome probabilities. The type of
each measurement is determined before reading its result, even
if the circuit depends on all earlier messages. We can fix the
tape because the potential below works for **either** fair
outcome individually. Syndrome bits in case 2 are never fixed
this way: they split the current prior by conditioning.

## 4. The entropy potential

For a random current character $Z$ at a fixed history let
$Z/U$ denote its coset modulo $U$. With Shannon entropies put
$$
 J=\sum_i d_i-D-(q-1)H(Z)+\sum_i H(Z/U_i).                   \tag{7}
$$
All entropies are under the current conditional law induced by
$Q$ and the fixed tape. In particular a quotient with several
preimages uses their **summed** probabilities. No linearity
assumption is made on the classical decoder.

**Lemma.** For each fixed tape, $J$ does not increase on
average over the remaining label uncertainty. This holds even
for input priors with restricted support.

Affine gates, phase translations and constant wires preserve
(7). Invertible coordinate changes are immaterial. A fresh
plus coordinate increases its owner's dimension and $D$ by
one, with zero additional entropy in all terms.

\newpage

For a nonconstant computational measurement let
$c=\#\{j:u\in U_j\}\ge1$ and $h=H(Z\mid Z/\langle u\rangle)$.
The dimension part drops by $c-1$, and $H(Z)$ drops by $h$.
For each $j$ not containing $u$, the quotient entropy drops by
$$
 H(Z/U_j\mid Z/(U_j+\langle u\rangle))
       \ \ge\ H(Z/U_j\mid Z/\langle u\rangle)=h .
$$
The inequality conditions on more information. The equality
holds because the two possible labels of each coset modulo
$\langle u\rangle$ are distinct modulo $U_j$. Other quotient
entropies stay fixed. The total drop is at least
$(c-1)-(q-1)h+(q-c)h=(c-1)(1-h)\ge0$.

In case 1 of the $X$ measurement the local dimension falls by
zero or one. Only its own quotient entropy can change, increasing
by at most that dimension loss. Translation does not change any
entropy.

In case 2 both $d_i$ and $D$ fall by one. Averaged over $B$,
the drop in $H(Z)$ is $H(B)$. For $j\ne i$, $U_j\subset W$
and $Z/U_j$ is equivalent to $(B,Z'/U_j)$, giving the same
average drop $H(B)$ in each such quotient. These terms cancel
the entire negative entropy term in the change of (7).
Finally $U_i=U_i'\oplus\langle u\rangle$; its old quotient is
equivalent to $Z'/U_i'$, and the new conditional entropy is
$H(Z'/U_i'\mid B)$. The net drop is exactly
$I(Z'/U_i':B)\ge0$. This proves the lemma.

## 5. From character uncertainty to overlap

Keep a fixed tape and denote the resulting pure-state squared
overlap for each label by $g_z$. At the end all systems except
the designated outputs have been measured or discarded with
the refinement in §3. Take any prior $Q$ supported where
$g_z>0$; the all-zero function needs no proof.

At a leaf let $\mathcal A$ be the affine support in (6) and
$\mathcal D=\{(x,\ldots,x):x\in\mathbb F_2^m\}$ the GHZ
diagonal. Positive overlap implies that
$\mathcal A\cap\mathcal D$ is nonempty and that the sign is
constant on this intersection: a nontrivial binary character
sums to zero on an affine space parallel to a direction where
it is nontrivial.

\newpage

Write $r=\dim(\mathcal A\cap\mathcal D)$, $a=m-r$, $c=D-r$.
All contributing labels at this leaf have
$$
                 g_z=2^{2r-D-m}=2^{-a-c}.                    \tag{8}
$$
The intersection pulls back to a translate of a subspace
$T\subset V$ of dimension $r$. Each $B_i$ is injective on
$T$ since a diagonal direction is determined by one block.
Consequently restriction $U_i\to T^*$ is onto. The random
character under the conditional prior lies in $T^\perp$.
Within a coset modulo $U_i$ there are at most $2^{d_i-r}$
such characters by rank-nullity. It follows that
$$
              H(Z)-H(Z/U_i)\le d_i-r .
$$
Inserting this into (7) gives
$$
 J_{\rm leaf}\ge qr-D+H(Z)
             \ge (q-1)(m+\log g_z).                           \tag{9}
$$
Indeed $qr-D=(q-1)r-c$ and $q\ge2$. Averaging (9) and
applying the lemma yields
$$
                 (q-1)(m+\mathbb E_Q\log g_z)
                                  \le J_{\rm in}.              \tag{10}
$$

## 6. A weighted sum over input phases

Initially the dimension part is $2N-N=N$.
Each quotient $Z/U_i$ consists of the bits on edges not
incident on $i$. For a full-support product law $R$,
subadditivity and the cross-entropy inequality give
$$
 \sum_i H(Z/U_i)
 \le (q-2)\sum_e H(Q_e)
 \le -(q-2)\mathbb E_Q\log R(z).
$$
The factor $q-2$ counts how many groups miss an edge. Combining
this with (7) and (10) gives
$$
          H(Q)+\mathbb E_Q\log\big(g_z R(z)^\theta\big)
                          \le N/(q-1)-m .
$$
Choosing $Q$ proportional to $g_zR(z)^\theta$ turns the left
side into the logarithm of the sum of these weights. This
choice after fixing the tape is legitimate because the lemma
holds for **every** prior. Average the resulting linear bound
over tapes to obtain (3) with $b=0$. Zeros of $R$ follow by
continuity, with the stated convention for $q=2$.

\newpage

## 7. Charging additional local gates

Allow additional local unitaries in a finite adaptive circuit.
For such a gate $U$ with Pauli expansion
$U=\sum_P c_P P$ set $s(U)=\sum_P|c_P|$ and charge
$2\log s(U)$. Let $b$ bound the total charge along every
circuit path (including formal outcomes). For a $k$-qubit
unitary $\sum_P|c_P|^2=1$ by Pauli orthogonality, so
$1\le s(U)\le2^k$. The Hadamard has $s=\sqrt2$.
Local operations given by unitary dilations can of course be
charged for the gates of those dilations.

Replace each extra gate by a random Pauli with probabilities
$|c_P|/s(U)$, keeping every classical decision rule and ignoring
the Pauli choice in those rules. This defines a base circuit.
We claim pointwise
$$
                        f_z\le 2^b f_z^{\rm repl}.             \tag{11}
$$
Fix all external coins and a full record of the measurement
outcomes, refining discards in a fixed basis. Use **unnormalized**
branch vectors and project onto the target at the end.
For this record the gates are fixed. Multilinearity writes
the projected vector as $\prod_U s(U)$ times an expectation
of replacement vectors multiplied by phases of modulus one.
The expectation uses the product of replacement probabilities
along the prescribed path; it is not a posterior given the
record. Convexity of the squared norm gives (11) after summing
records and averaging coins. Retaining the squared branch norms
in this calculation accounts for the different outcome
probabilities in the two protocols. Applying the base bound
proves (3) in full.

## 8. Strong converse and rate

Let $P$ be the actual crossing phase law. In (3) take
$R(z)=P(z)^\alpha/C_\alpha$ with $C_\alpha=\sum_z P(z)^\alpha$,
and put $\lambda=(q-1)(\alpha-1)/\alpha\in(0,1]$.
Hölder's inequality and $0\le f_z\le1$ give
$$
 \begin{aligned}
 F&=\sum_z P(z) f_z\\
  &\le\left(\sum_z P(z)^{\alpha\theta} f_z\right)^\lambda
                   \left(\sum_z P(z)^\alpha f_z\right)^{1-\lambda}\\
  &\le 2^{\lambda(N/(q-1)-m+b)}
                             C_\alpha^{1/\alpha}.
 \end{aligned}
$$
Here $\alpha\theta\lambda+\alpha(1-\lambda)=1$.
At $\lambda=1$ omit the second factor. Independence gives
$\log C_\alpha=(1-\alpha)\sum_e n_e H_\alpha(p_e)$, proving (4).

\newpage

If the target rate strictly exceeds (5) and $b=o(n)$, fix
a minimizing partition and then a fixed $\alpha>1$ sufficiently
close to one. Continuity of the binary Rényi entropy at one
makes the bracket in (4) positive and linear in $n$, including
when $m$ is rounded down. Testing the target projector bounds
the trace norm error below by $2(1-F)$, so it tends to two.
More generally, attaining a rate above (5) by $\Delta>0$
with vanishing error requires $\liminf b/n\ge\Delta$.

**Achievability.** We recall why the familiar lower bound uses
only the specified gates [2,3]; see also [7, §III.A] for
network GHZ distribution. A block of $l$ independent
pairs with phase string $z$ is
$$
          2^{-l/2}\sum_x(-1)^{z\cdot x}|x,x\rangle.
$$
Applying the same invertible binary linear transformation $M$
at both ends changes the phases to $M^{-\mathsf T}z$.
These transformations use CNOTs and wire permutations.
Measuring a transformed pair in $X$ at both ends and adding
the results reveals one transformed phase bit.

For $h_2(p)<1$ and small fixed $\epsilon>0$, use the first
$k=\lceil l(h_2(p)+2\epsilon)\rceil$ rows of a uniform
invertible phase transform as the syndrome. The set of strings
of self-information at most $l(h_2(p)+\epsilon)$ has probability
tending to one and size at most $2^{l(h_2(p)+\epsilon)}$.
For any nonzero difference, the chance of syndrome zero is
$(2^{l-k}-1)/(2^l-1)\le2^{-k}$. A union bound gives a fixed
transform allowing recovery of the whole phase string with
probability tending to one. Correct the remaining pairs by
local $Z$ gates. Ignore edges of zero asymptotic supply.

For the triangle, with $2s$ clean pairs per edge use $s$ trees
centered at each vertex, giving $3s$ outputs. Generally the
integer spanning-tree packing theorem as stated and used in
[3, §4.3] gives the floor of the minimum crossing supply
divided by $q-1$. To attach a child, use the parent's GHZ bit
as control into its half of the next Bell pair, measure that
half in $Z$, and correct the other half by $X$ according to
the message. This creates the extended GHZ state. On simultaneous
decoding success the output is exact. The graph is fixed, so
a union bound over edges suffices for vanishing error on the
entire target. Taking $\epsilon$ to zero gives (5) as a
supremum; any strictly smaller positive rate is obtained by
discarding surplus states. This proves both theorems.

\newpage

## 9. An exact finite-block optimum

The order-two bound is sharp even for noisy inputs. In this
section return to the equal triangle and the base class ($b=0$).
Set $t=1-2p$ and $u=(1-p)^2+p^2=(1+t^2)/2$.

**Corollary.** If $n$ is even and $m\ge3n/2$, the maximum
squared fidelity equals
$$
                    F_{\max}=2^{3n/2-m}u^{3n/2}.              \tag{12}
$$
For every fixed rate $R\ge3/2$, including odd input sizes,
$$
 \lim_{n\to\infty}-\frac1n\log F_{\max}(n,\lfloor nR\rfloor)
                   = R-\frac32+\frac32 H_2(p),                \tag{13}
$$
where $H_2(p)=-\log u$ is order-two Rényi entropy, distinct
from $h_2(p)$. The same limit holds for the supremum with any
fixed sublinear charge budget.

Indeed (2) at $\alpha=2$ gives the required upper bound on
fidelity. For even $n$ use all pairs directly in the three
tree types, $n/2$ of each type. In the fusion step of §8,
with Bell labels $z_1,z_2$, a computational measurement result
$y$ leaves phases $(-1)^{z_1 x+z_2(x+y)}$ on the common bit
$x$ after the bit correction. Up to a global sign this is
exactly a GHZ state with phase $z_1+z_2$ modulo two. The
overlap is one for equal labels and zero otherwise. Since the
pairs are independent the $3n/2$ simultaneous tests contribute
$u^{3n/2}$. Fill the remaining targets with $|000\rangle$,
each giving a further factor $1/2$. This proves (12). For
odd $n$ ignore one triangle and apply the same procedure,
losing at most a constant in the log lower bound on fidelity.
The charge term is $o(n)$, proving (13).

The product hypothesis on $R$ in (3) is essential. At
$m=3n/2$ with even $n>0$, this protocol has $f_z=1$ on
exactly $2^{3n/2}$ labels: each fused pair of phase bits must
agree. Giving those labels uniform weight would put $2^{3n/4}$
on the left side of (3) for $q=3$, versus one on the right.
This law correlates different edges. The arbitrary prior $Q$
in (10) must not be confused with the product law $R$.

\newpage

## 10. Comparison and limits

- The edge hashing and tree protocol is prior work [1–4].
  Ishihara, Roga and Takeoka [4, Theorem 2] give general
  network bounds with edge distillable entanglement below
  and entanglement cost above. The dephased family need not
  have equal values. Our upper bound uses the hashing rate
  itself, at the price of the gate restriction.
- Shekhar and Elkouss [3, Theorems 2.2, 6.3 and 7.1] treat
  pure edges, including a strong converse, and a locally
  flagged family. Here the phase bits are **not** locally
  supplied flags. Resolving them in the proof does not make
  them available for protocol decisions.
- Multipartite CSS hashing [5] and mixed-state GHZ protocols
  [6, §III] give constructions. Our upper bound allows the
  choice of every subsequent parity check to depend on the
  full previous transcript. It is not an optimization within
  a fixed hash or a fixed choice of trees. The conference-key
  setting in [8, Theorem 5] concerns a different task and
  communication model.
- For $p=0$, (3) with a point mass for the three-group
  partition gives $F\le 2^{3n/2-m}$ for the base triangle.
  At $p=1/2$, (2) with $\alpha=2$ gives $F\le 2^{-m}$,
  attained by all-zero product output. We do not claim an optimal decay exponent throughout
  the interval between (1) and rate $3/2$.

- The theorem leaves room for protocols with many basis
  changes or other gates outside the class. A count in one
  implementation is an upper bound on its charge, not an
  intrinsic lower bound on the cost of the channel. The
  necessity in §8 applies to every implementation as specified.
  Exponential decay concerns unconditional protocols, including
  all failure branches.

The key distinction from simply measuring all input pairs
in the computational basis is that phase syndromes can steer
later operations. Forgetting them may change even the joint
computational output and reference law. The character update
in §3 retains precisely this conditioning. In particular the
bound does not presuppose a simulation by classical processing
of the input bits.

\newpage

## References

1. Q. Qian, [Physics Commons PC-90303, proposal #2938](https://github.com/OpenRSI-Foundation/physics-commons/issues/2938) and [calibration script](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/dephased-bell-triangle-to-ghz-rate/verify.py).

2. C. H. Bennett, D. P. DiVincenzo, J. A. Smolin and W. K. Wootters, [Mixed State Entanglement and Quantum Error Correction](https://arxiv.org/pdf/quant-ph/9604024v2), §3.2.3.

3. S. Shekhar and D. Elkouss, [An Entanglement Monotone for GHZ Distillation](https://arxiv.org/pdf/2611.37558v1), §§2, 4.3, 6–7.

4. M. Ishihara, W. Roga and M. Takeoka, [Fundamental limits of multipartite entanglement and common key distribution in quantum networks](https://arxiv.org/pdf/2611.38674v1), Theorems 1 and 2.

5. E. Hostens, J. Dehaene and B. De Moor, [Hashing protocol for distilling multipartite CSS states](https://arxiv.org/pdf/quant-ph/0510096v3).

6. F. Salek and A. Winter, [New Protocols for Conference Key and Multipartite Entanglement Distillation](https://arxiv.org/pdf/2308.01134v2), §III.

7. C. Meignant, D. Markham and F. Grosshans, [Distributing Graph States Over Arbitrary Quantum Networks](https://arxiv.org/pdf/1811.05445v3), §III.A.

8. J. Neumann, H. Kampermann, D. Bruß and A. Trushechkin, [Bounds on quantum conference key agreement in pair-entangled networks](https://arxiv.org/pdf/2605.18399v1), Theorem 5.
