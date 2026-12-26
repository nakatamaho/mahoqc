# From nuclear isometries to symmetry blocks

M4, independent derivation for review. Use [notation](../../formulation/notation.md),
[working notes](../../notes/symmetry/m4-symmetry-notes.md) and the
[specification](../../formulation/symmetry/point-groups.md). Assume distinct
point nuclei, field-free scalar orbitals and complete, orbit-equivalent
shells. Work over the complex numbers for decomposition only. The following
intermediate identities have their own anchors.

## Equation index

| Equation ID | Brief description | Canonical link |
| --- | --- | --- |
| [`SYM-EQ-101`](#sym-eq-101) | Reconstruction from distances | [`SYM-EQ-101`](#sym-eq-101) |
| [`SYM-EQ-102`](#sym-eq-102) | Orthogonal lift from an invariant subspace | [`SYM-EQ-102`](#sym-eq-102) |
| [`SYM-EQ-103`](#sym-eq-103) | Average of a rectangular intertwiner seed | [`SYM-EQ-103`](#sym-eq-103) |
| [`SYM-EQ-104`](#sym-eq-104) | Regular multiplicities and central eigenvalues | [`SYM-EQ-104`](#sym-eq-104) |
| [`SYM-EQ-105`](#sym-eq-105) | Split regular space and restrict | [`SYM-EQ-105`](#sym-eq-105) |
| [`SYM-EQ-106`](#sym-eq-106) | Polynomial substitution coefficients | [`SYM-EQ-106`](#sym-eq-106) |
| [`SYM-EQ-107`](#sym-eq-107) | Row transfer on one copy | [`SYM-EQ-107`](#sym-eq-107) |
| [`SYM-EQ-108`](#sym-eq-108) | Continuous frequency selection | [`SYM-EQ-108`](#sym-eq-108) |
| [`SYM-EQ-109`](#sym-eq-109) | Two-electron covariance by contraction | [`SYM-EQ-109`](#sym-eq-109) |
| [`SYM-EQ-110`](#sym-eq-110) | Real commutant of paired characters | [`SYM-EQ-110`](#sym-eq-110) |
| [`SYM-EQ-111`](#sym-eq-111) | Orthogonality defect of an action in a stored frame | [`SYM-EQ-111`](#sym-eq-111) |
| [`SYM-EQ-112`](#sym-eq-112) | Magnification of a missing invariance of the overlap | [`SYM-EQ-112`](#sym-eq-112) |
| [`SYM-EQ-113`](#sym-eq-113) | The same for an operator | [`SYM-EQ-113`](#sym-eq-113) |
| [`SYM-EQ-114`](#sym-eq-114) | Commutator of an invariant projector with a stored action | [`SYM-EQ-114`](#sym-eq-114) |

## A. Operations and projection

Any rigid motion permuting a finite cloud fixes the arithmetic centroid
$\mathbf o$ by linearity of averaging. Thus only an orthogonal matrix about
that point remains: preservation of all lengths gives preservation of scalar
products by polarization, hence orthonormal columns. Its determinant is
$+1$ or $-1$; a real eigenaxis with eigenvalue equal to the determinant
leaves a two-plane on which the action is a rotation. This includes mirrors
(zero angle with axis reversal) and inversion (half turn with reversal).
Let $Y$ have columns $\mathbf R_A-\mathbf o$, $\Delta_{AB}=R_{AB}^2$ and
$H=I-\mathbf1\mathbf1^T/N_{\mathrm{nuc}}$. Expanding squared lengths and
annihilating both one-index terms gives

<a id="sym-eq-101"></a>
**Equation `SYM-EQ-101`**

$$
Y^TY=-H\Delta H/2,\qquad Y M_g=Q_gY,\qquad M_g e_A=e_{\pi_g(A)}.
$$

A permutation preserving charges and distances therefore preserves every norm
$\|Yv\|$, including zero: the map from $Yv$ to $YM_gv$ is well defined and
isometric. Extend freely on the orthogonal complement. Rank three gives a
unique operation, rank two gives both normal signs, rank one gives O(2)
and possibly axial reversal, rank zero gives O(3). Composition acts on the
left in both spaces. Starting with identity and successively adjoining
missing elements and all products generates the finite group: each strict
increase consumes at least one element and positive powers contain inverses.

Call rotations of determinant +1 **proper**. For each nonidentity proper
rotation count its poles, the two points it fixes on the unit sphere.
Let h count all proper rotations, including identity, with $h>1$.
The s operations fixing a pole form its stabilizer, a cyclic group of
turns around the axis. Its orbit (all images) has size $h/s$ since each
image occurs s times.
Counting fixed pairs by pole orbit gives $\sum_s(1-1/s)=2-2/h$, summing
once per orbit including repetitions. There are two or three orbits: each
term is at least one half and less than one. Two require both orders h,
so one common axis. For three, sorted orders have reciprocal sum above
one: the first is two and the second two or three. This leaves $(2,2,n)$
with $h=2n$, or $(2,3,k)$ with $k=3,4,5$ and $h=12,24,60$ respectively.
In the first case the index-two axial subgroup leaves the other rotations
as transverse half turns (for three half turns choose any one of their axes).
Indeed, for $n>2$ the unique pair of poles of order n must be preserved as
a set; for $n=2$ two distinct half turns can multiply to a half turn only
if their axes are perpendicular.

In the other cases there is no invariant line: rotations preserving a line
are axial or transverse half turns. Thus each pole orbit has zero mean and
isotropic second moment (otherwise a distinct eigenline survives). For
order 12 a threefold pole orbit has four points. The other three form a
triangle at height $-1/3$ about one pole: a regular tetrahedron. For orders
24 and 60 the unique highest-order orbit includes antipodes. Removing one
pair leaves a square in the equator or two pentagons exchanged by inversion.
For the latter, the axial second moment gives $2+10z^2=12/3$, fixing both
latitudes. These are the octahedron and icosahedron; in each case the
vertex count times the order fixing a vertex already bounds the rotations.

A negative element (determinant −1) takes the proper subgroup to itself
by conjugation: replacing each rotation R by $Q R Q^{-1}$ preserves its
determinant. Multiplying one negative element by every proper element gives
all negative elements, since the quotient of two negative elements is proper. For the trivial
proper group its square is identity, giving reflection or inversion. For a
cyclic axis, preserving its direction gives a vertical reflection; reversing
it allows a planar turn whose square is axial, hence modulo axial turns
only zero or half a step. For dihedral rotations also preserve the set of
transverse axes. Multiply by a transverse half turn if needed to reverse z;
the same two steps give horizontal or staggered extensions. For three
perpendicular twofolds the induced axis permutation squares to identity,
so choose a fixed axis. For the octahedral and icosahedral groups O and I, any rotation taking
the group to itself by conjugation must preserve
the highest pole set, hence belongs to the group. For the tetrahedral group T it may exchange the
two opposite tetrahedra; their union is a cube and its rotations have T as
an index-two subgroup. Negating these normalizing rotations gives exactly
the inversion and mirror extensions distinguished in the [design](../../design/symmetry.md).

For noisy data and a candidate permutation group, take the orthogonal
projector onto the best rank-r row space of $Y$ (the first r right singular
vectors). Average the matrices obtained by permuting both indices together. The average commutes
with every permutation by reindexing. If its leading r eigenvectors are
separated from the rest, their span is invariant. Take these as orthonormal
rows of $V$; $V^TV$ is the invariant projector. Then

<a id="sym-eq-102"></a>
**Equation `SYM-EQ-102`**

$$
L_g=VM_gV^T,\qquad L_g L_{h'}=VM_g(V^TV)M_{h'}V^T=L_{gh'},\qquad L_g^T=L_{g^{-1}}.
$$

Fit a single frame by a thin singular value decomposition of $YV^T$.
Its polar factor $O$ is the left singular columns times the transpose of
the right singular columns. Set $Q_g=O L_g O^T\pm(I-OO^T)$, taking both
normal signs for a plane and dropping the zero complement for rank three.
The signs multiply independently since the two spaces are orthogonal.
In singular coordinates maximizing the trace pairing with an isometry
maximizes a positive weighted sum of diagonal entries bounded by one.
Full column rank fixes the factor. For exact data $Q_gYV^T=YV^T L_g$;
the Gram matrix of $YV^T$ and hence its positive square root commute with
$L_g$. Removing this square root on the right therefore preserves the same
relation for the isometry. With noise this constructs a consistent
trial action, not a proof of a nearby exact symmetry.

On coordinate arrays the map $Y\mapsto Q_gYM_g^T$ is orthogonal. Its group
average is self-adjoint by inversion and fixed by every element by left
translation. It acts identically on fixed arrays, hence is idempotent and
minimizes squared displacement at **fixed** action by Pythagoras. This gives
[`SYM-EQ-002`](../../formulation/symmetry/point-groups.md#sym-eq-002),
after replacing g by its inverse, with normalized invariant integration for
continuous factors. It does not minimize over frames. If each site moves at
most t, an input image misses its partner by at most $2t$ by orthogonality
and the triangle inequality. Each distance can change by $2t$ on **each**
side of a match: $4t$ is necessary, not sufficient.

<a id="bounds-and-direct-fits-for-part-a"></a>
### Bounds and direct fits for part A

Stack $Y$ over $YM_g$. For any orthogonal Q, replace the upper block by
$W=(Y+Q^T YM_g)/2$ and the lower by $QW$. This has rank at most three
and squared Frobenius error $\|QY-YM_g\|_F^2/2$. In singular coordinates
any rank-three approximation misses at least the squared tail beyond the
first three singular values: its column projector retains a sum of squared
singular values weighted by diagonal entries in $[0,1]$ summing to at most
three. Thus twice the tail divided by site count bounds the squared RMS
from below, independently of the covariance fit.

For a fixed involution of sites write $s_A=(Y_A+Y_{\pi(A)})/2$ and
$d_A=(Y_A-Y_{\pi(A)})/2$. They occupy orthogonal site spaces. For unit
axis z and $P=zz^T$, an axial projection retains $P d_A$ with reversal,
$P Y_A$ without it. Maximizing total retained squared norm therefore takes
the leading right singular direction of the corresponding row array.
A half turn retains $P s_A+(I-P)d_A$, a mirror $P d_A+(I-P)s_A$.
For the half turn the discarded components are $(I-P)s_A$ and $P d_A$.
Their cross term sums to zero by pairing. Their lengths are respectively
$\|s_A\times z\|$ and $|d_A^T z|$. Stack these linear maps before taking
the norm, exchanging s and d for the mirror. The minimum cost is the square
of the last singular value, attained on its right singular space. On a line
the cost is instead the squared singular tail plus, for reversal, the
squared norm of the discarded half-sums. In a tied extremal
space a line collision is one linear equation in the axis. Substituting
coordinates proportional to $(1,u,u^2)$ truncated to the space dimension
excludes at most two u per pair unless the pair always coincides.

For a noncollinear triple with a swapped pair, let x be the unit pair
difference and z the normalized component of the third site's offset from
the midpoint perpendicular to x. Reflection normal to x exchanges the pair
and fixes the third site if the offset is perpendicular to x: the centroid
then lies on the perpendicular bisector. Reflection normal to $z\times x$
fixes the entire plane. The product reverses x and the plane normal, so
it is a half turn about z. Both generators therefore fix the labeled array
under their assigned maps, and the average has zero displacement. Without
perpendicularity this frame gives only a candidate, not an optimum.

For a single square orbit in cycle order the centroid removes the common
height. Write the fitted columns as $r x,r y,-r x,-r y$ for orthonormal x,y.
The squared cost is a constant plus $4r^2-4r(x^T d_1+y^T d_2)$ with d the
opposite half-differences. For nonnegative r the trace argument gives the
polar two-frame of these differences, then r is half the sum of their
singular values. Any missing singular direction admits an orthonormal
completion. A stabilizing vertical mirror fixes the canonical first radius
but not its laboratory direction. A singleton adds no orientation term if
forced to the origin, or if already centered: in the latter case its axial
projection and the orbit's average height both vanish.

For a single tetrahedral or octahedral vertex orbit the stabilizer contains
a nontrivial turn, so its fixed seed lies on one line. Transport one unit
seed by the assigned operations to form the template U (zero column for a
fixed center). All fixed arrays in a lab frame F are then $r F U$ with
signed scale r. Allowing an improper F adds nothing: negate both F and r.
For nonnegative scale, minimize the squared error by maximizing the trace
pairing of F with $Y U^T$ as in the lift. The polar factor attains the sum
of the singular values, including for a singular product by orthogonal
completion. Dividing that sum by the number of vertices gives the fitted
radius by completing the square; zero forces a collision. These reductions select frames for
[`SYM-EQ-002`](../../formulation/symmetry/point-groups.md#sym-eq-002),
not a different projection.

The same template argument applies whenever the stabilizer average has
trace one: it is an orthogonal projector by the averaging proof, hence
its image is a line. Trace zero forces the center. At a fixed input
centroid, allowing each orbit its own frame relaxes the shared-frame
constraint. Squared residuals add over disjoint sites, so the sum of the
independent minima is a lower bound. A common frame reproducing those
individual fits attains it. Separately, any nonidentity proper rotation
in the kernel of the site action fixes each projected vector, forcing
all of them onto its axis. This includes powers of improper operations;
only the sign along the axis can then affect the site pairing.

## B. Recovering the table and matrices

Take two p shells on the C3v axis. Each z orbital is unchanged; each (x,y)
plane rotates by thirds of a turn and reflects in a vertical plane. A plane
has no line preserved by both operations, even over the complex numbers:
the mirror exchanges the rotation eigenlines. Choose x in the mirror, y
normal to it. The plane occurs twice, one
**copy** per shell, with x and y the two **rows**. A symmetric Fock matrix
commuting with the mirror cannot mix x with y; the turn forces identical
two-by-two shell mixing for x and y. The two z functions have their own block.

A representation assigns matrices respecting multiplication. An irreducible
one has no proper nonzero invariant subspace. A species groups equivalent
irreducibles (the same action after a basis change). Its character is the
trace, constant on each class of operations related by conjugation
(changing axes by an operation of the group). An
intertwiner maps between actions so acting before or after the map agrees.
The commutant consists of maps commuting with one action; compression means
taking matrix elements in an orthonormal basis of a chosen subspace. A
regular action permutes basis vectors indexed by group elements.

### Averaging and characters

Compare [Serre](../../references/bibliography.md#serre-1977), §§2.2–2.3,
pp. 13–17, Prop. 4, Cors. 1–3 and Thms. 3–5 for averaging, coefficients,
character multiplicities and the norm test. Average any positive inner
product over the group so each matrix preserves
it (is unitary). The orthogonal complement of any invariant subspace then
stays invariant too, giving a decomposition by induction. A map
intertwining two irreducibles has invariant kernel and image, hence is zero
or an isomorphism. For an intertwiner from a complex irreducible to itself subtract an eigenvalue times
identity; the nontrivial kernel forces the difference to vanish. For one
chosen model per equivalence class, average any rectangular matrix $A$;
left translation makes the result intertwine. In the equal case trace fixes
the scalar. Write $n=|\mathcal G|$.

<a id="sym-eq-103"></a>
**Equation `SYM-EQ-103`**

$$
\frac1n\sum_g D^{[t]}(g)A D^{[w]}(g)^\dagger=
\begin{cases}0&t\ne w,\\ I\operatorname{Tr}(A)/d_t&t=w.\end{cases}
$$

Taking elementary matrices and individual entries gives coefficient
orthogonality; summing diagonal pairs gives character orthogonality.
The left regular action $\mathscr L_g e_x=e_{gx}$ has trace n at identity
and zero elsewhere. Its character inner product with each irreducible
therefore equals its dimension. Conjugation permutes the summands of a
class sum, so on each copy that sum is scalar; take the trace again. For
class $C$ and representative $x_C$,

<a id="sym-eq-104"></a>
**Equation `SYM-EQ-104`**

$$
\mathbb C[\mathcal G]\simeq\bigoplus_t \mathbb C^{d_t}\otimes\mathbb C^{d_t},\qquad
\left.\sum_{g\in C}\mathscr L_g\right|_t=z_{tC}I,\qquad z_{tC}=|C|\chi^{[t]}(x_C)/d_t.
$$

Compare [Serre](../../references/bibliography.md#serre-1977), §§2.4–2.5,
pp. 18–20, Prop. 5 and corollaries, Prop. 6, Thms. 6–7 and Prop. 7 for
regular multiplicities, central scalars, completeness and column products.
[Dixon](../../references/bibliography.md#dixon-1967), pp. 446–447 (1)–(2),
uses these scalars as coordinates of Burnside class-product eigenvectors.
The subsequent prime field and power reconstruction, pp. 447–449 (3)–(9),
are not needed for our numerical characters and do not supply matrices.

Here the first factor carries the action. Think of the group algebra as
linear combinations of operations, multiplied by expanding all products.
Its center consists of the combinations commuting with every operation:
their coefficients must be constant on each class. Thus class sums are a
basis. Mapping each central element to its list of scalars, one per species,
loses nothing: if they all vanish, its regular action vanishes, and applying
that action to $e_1$ recovers every coefficient. There are therefore at most
as many classes as species. Conversely orthogonal characters are independent
functions on classes. Thus the counts agree, the weighted character matrix
is square unitary and every list of scalars occurs exactly once.
Multiplication on the center has **one** common eigenline per species, not
one per regular copy. Use columns of $U$ equal to class indicators divided
by the square root of class size. Then $M_C=U^T(\sum_{g\in C}\mathscr L_g)U/|C|$
acts on this space with eigenvalues $a_{tC}=z_{tC}/|C|$. Inverse classes
give adjoints, so these commuting matrices also commute with their adjoints.
Their Hermitian parts $(M_C+M_C^\dagger)/2$ and $(M_C-M_C^\dagger)/(2\mathrm i)$
retain cosine and sine information; without the latter conjugates merge.
Character norm one gives $d_t=\sqrt{n/\sum_C |C||a_{tC}|^2}$ and
$\chi^{[t]}(x_C)=d_t a_{tC}$.

### From characters to one copy

First test the indicator, the mean $\langle\chi^{[t]}(g^2)\rangle_g$.
To see what it measures, average the action $A\mapsto D(g)A D(g)^T$ on
square matrices, then transpose. On elementary matrices the trace of each
such composed map is $\sum_{b,c}D_{bc}(g)D_{cb}(g)$, the trace of $D(g)^2$.
Averaging projects onto fixed matrices, which satisfy $D(g)A=A D(g)^{\ast}$
by unitarity. These intertwiners have dimension zero or one by the argument
above. The transpose on a single line gives sign plus for symmetric and
minus for skew matrices.
By [Serre](../../references/bibliography.md#serre-1977), §13.2, pp. 106–109,
Thm. 31 and Props. 38–39, zero indicates a distinct conjugate, $+1$ a real
form and $-1$ quaternionic type. Real trace alone does not suffice. For zero
here the complex scalar character is already the matrix. Reject $-1$.

For $+1$ apply the real projector $d_t\langle\chi^{[t]}(g)^{\ast}\mathscr L_g\rangle_g$.
Its scalar on each species is one or zero by trace and orthogonality; its
rank is $d_t^2$ (that many independent real columns remain). Right permutations $\mathscr R_g e_x=e_{xg^{-1}}$ commute
with left ones. Every commuting map is determined by its image of $e_1$,
so these n independent maps span the real commutant. Taking symmetric parts
shows $(\mathscr R_g+\mathscr R_g^T)/2$ span all symmetric commuting maps.
Compress them to the current range. Its projector commutes with the left
action, so each eigenspace remains invariant even after earlier splits that
do not commute with this one. With multiple copies a projector onto just
one, extended by zero, is symmetric and commuting. Thus some compression
is nonscalar. Repeat inside one eigenspace to obtain $d_t$ real orthonormal
columns $W$. Restricting the left action gives

<a id="sym-eq-105"></a>
**Equation `SYM-EQ-105`**

$$
D^{[t]}(g)=W^\dagger\mathscr L_gW,\qquad
D^{[t]}(g)D^{[t]}(h')=W^\dagger\mathscr L_g(WW^\dagger)\mathscr L_{h'}W=D^{[t]}(gh').
$$

### Why these cases suffice

Quaternionic types cannot arise here. With inversion, each improper
operation is a proper rotation times central inversion, which acts by one
sign on an irreducible. Without inversion the map $Q\mapsto(\det Q)Q$
embeds the group into SO(3): only $\pm I$ can map to identity. Cyclic groups have scalar roots;
dihedral rotations pair inverse axial weights by a half turn, giving real
planes for distinct weights. For self-inverse weights the remaining half
turn squares to identity and splits into signs. For proper polyhedral groups
the constructions below exhaust the dimension sum:

- T acts on four vertices by even permutations. Its normal subgroup of
  identity and three half turns gives a cyclic quotient of order three.
  The three lifted scalars and irreducible vector exhaust order 12.
- O permutes four body diagonals as the full symmetric group. Take trivial,
  sign, vector, sign-twisted vector (different traces on a quarter turn), and
  the sum-zero plane on the three opposite face pairs. The last action
  factors onto the triangle group; squared dimensions total 24.
- I has axes through opposite vertices, face centers and edge centers of an
  icosahedron. Counting gives 15 half turns, 20 third turns and 12 each of
  the two unsigned fifth-turn angles. The vector trace $1+2\cos\theta$ and
  its algebraic conjugate exchange the two fifth-turn values (apply the
  golden-ratio field conjugation to the rotations in standard vertex
  coordinates: a rotation maps a spanning vertex triple to another, so its
  entries lie in that field). The two cosines are $(\pm\sqrt5-1)/4$, so
  traces differ and both models are real. Traceless quadratics have trace
  $1+2\cos\theta+2\cos(2\theta)$ by axial weights. In the cyclic vertex coordinates
  $(0,\pm1,\pm(1+\sqrt5)/2)$ and cyclic permutations, even sign flips
  and cyclic coordinate permutations generate a tetrahedral subgroup of
  order 12. Act by left multiplication on its five left cosets (sets formed
  by multiplying the subgroup on the left by one rotation). Stabilizers
  are conjugates; axes
  of each order are transitive with opposite poles equivalent. Incidence
  gives $5\cdot3/15=1$ fixed coset per half turn, $5\cdot8/20=2$ per
  third turn and none per fifth turn. Removing the constant vector gives
  traces $4,0,1,-1,-1$ in the indicated order including identity, with
  squared norm $(16+20+24)/60=1$. These traces each have norm one by the
  counts above; with the scalar their squared dimensions sum to 60.

The vector action is irreducible over the reals since no common line is
preserved, and over the complex numbers since an invariant complex line
would yield an invariant real line or plane. These arguments bound the
required forms, not data for generating a table. For distinct conjugates,
real and imaginary coordinates of one complex line give the rotation in
[`SYM-EQ-005`](../../formulation/symmetry/point-groups.md#sym-eq-005).

## Shell action and row projection

Compare [Dupuis and King](../../references/bibliography.md#dupuis-king-1977),
pp. 615–616 (2)–(3), (5)–(11): Cartesian coefficient actions need not be
orthogonal in the Euclidean metric. Pull a function back by the inverse
motion. The radial contraction at A
moves unchanged to $\pi_g(A)$; the local argument there is $Q_g^T\mathbf y$.
Expand each power by the multinomial theorem. For nonnegative integer
arrays $J$ with row sums $\mathbf a$ and column sums $\mathbf b$, the raw
coefficient of $\mathbf y^{\mathbf b}$ is

<a id="sym-eq-106"></a>
**Equation `SYM-EQ-106`**

$$
[\mathbf y^{\mathbf b}] (Q_g^T\mathbf y)^{\mathbf a}=
\sum_J\prod_{u=1}^3\left(a_u!\prod_{v=1}^3\frac{(Q_g)_{vu}^{J_{uv}}}{J_{uv}!}\right).
$$

Here $u,v$ are spatial axes. Dividing source and target component factors
as in [`GBS-EQ-008`](../../formulation/basis/gaussian-basis.md#gbs-eq-008)
gives the normalized action (source factor in numerator). Orthogonality
preserves the Laplacian by the chain rule, so harmonic columns transform
within their span. Substituting [`GBS-EQ-014`](../../formulation/basis/gaussian-basis.md#gbs-eq-014)
on both sides gives the unique intertwining solve. No extra sign for
improper operations: inversion already contributes $(-1)^{\ell}$.

[Serre](../../references/bibliography.md#serre-1977), §§2.6–2.7, pp. 21–24,
Thm. 8 selects all copies together; Prop. 8 separates and transports rows.
The inverse with indices reversed is the conjugated entry by unitarity.
Apply the coefficient average in [`SYM-EQ-007`](../../formulation/symmetry/point-groups.md#sym-eq-007)
to row $f$ of copy $j$ in an orthonormal decomposition. By elementary-entry
orthogonality the surviving term is

<a id="sym-eq-107"></a>
**Equation `SYM-EQ-107`**

$$
E^{[t]}_{bc}v^{[w]}_{fj}=\delta_{tw}\delta_{cf}v^{[t]}_{bj}
$$

with the right side understood as zero on a different species. Thus the
first diagonal projector finds one vector per copy and off-diagonal units
transport the **same** copy frame to the other rows. Adjoint and product
laws follow on this spanning set. Independently choosing bases per row
would lose alignment. For a nonreal character choose orthonormal projected
vectors $v_j$ in one sector; conjugates are orthogonal to the entire sector.
Hence $\sqrt2\Re v_j,-\sqrt2\Im v_j$ are orthonormal and multiplication
by a character rotates their coefficient plane with the stated sign.

For the [retained action](../../formulation/symmetry/point-groups.md#sym-eq-009),
$XX^TS$ projects in the S metric because $X^TSX=I$. Thus the residual
$Z=T_gX-XA_g$ has $X^TSZ=0$ and $Z^TSZ=I-A_g^TA_g$ by expansion.
Zero leakage makes each residual column null. Since $T_g$ preserves null
functions, composing the actions then gives $A_g A_{h'}=A_{gh'}$. A full
S-isometry can mix large and small overlap eigenmodes after rescaling by
their square roots, so a truncated span need not be closed.

## Linear and atomic limits

[Serre](../../references/bibliography.md#serre-1977), Ch. 4, pp. 32–34
extends averaging and row projection to compact groups by invariant integration.

Choose z along the line. Each transverse factor $x\pm\mathrm i y$ gains
$\exp(\mp\mathrm i\theta)$ under inverse rotation, so degree $\ell$ bounds
the Fourier order. For integer frequencies $a,b$ (not orbital indices),

<a id="sym-eq-108"></a>
**Equation `SYM-EQ-108`**

$$
\frac1{2\pi}\int_0^{2\pi}\exp(\mathrm i(a-b)\theta)\mathrm{d}\theta=\delta_{ab}.
$$

For unequal orders the endpoint exponentials cancel. Reflection in xz
interchanges opposite weights, so positive frequency gives a real irreducible
cosine/sine plane, with no separate mirror label. Weight zero admits either
mirror sign (scalar AO polynomials on axis give only plus). If axial reversal
exists, multiplying it by a half turn gives central inversion. Sum and
difference with the inverted function separate g and u.

For a single center subtract radial traces recursively: the Laplacian of
$r^{2k}H_{\ell}$ for harmonic homogeneous $H_{\ell}$ is
$2k(2\ell+2k+1)r^{2k-2}H_{\ell}$ by product differentiation (k counts
radial powers). Each lower degree term thus has a preimage, inductively.
Subtracting the degree $\ell-2$ polynomial count from the degree $\ell$
count leaves $2\ell+1$ harmonics. At fixed axial weight m, monomials in
$x\pm\mathrm i y$ and z have transverse degree $|m|,|m|+2,\ldots$ up to
$\ell$; subtraction leaves exactly one for each $|m|\le\ell$. Use squared
norm $\int_{S^2}|H_{\ell}|^2\mathrm{d}\Omega$ with sphere area measure;
rotation generators are skew-adjoint by invariance. Infinitesimal rotations
connect adjacent axial weights: acting with $(x\pm\mathrm i y)\partial_z-z(\partial_x\pm\mathrm i\partial_y)$
shifts the weight by one, with squared norm factor $\ell(\ell+1)-m(m\pm1)$
(by multiplying the adjoint pair and using harmonicity and homogeneity).
The links are nonzero except at the endpoints. Axial projection isolates
each weight, so no proper nonzero invariant space remains. Radial copies
can come from different shell degrees (s and the trace of d). Projection
by $X^TS$ preserves their row relations by retained closure; select and
orthonormalize independent first rows there and apply the same combinations
to every row, exhausting the retained rank without a second cutoff.

## C. Self-consistency and the real-pair exception

Change integration variables by the same rigid motion on both electrons.
The measure, distances, Laplacian and nuclear potential are unchanged.
Consequently S and h are invariant by congruence and the ERI is unchanged
by inserting $T_g$ on all four slots. For either M3 contraction $\mathcal A$
(direct or exchange), inserting two matrices through the density gives

<a id="sym-eq-109"></a>
**Equation `SYM-EQ-109`**

$$
T_g^T\mathcal A[T_g D T_g^T]T_g=\mathcal A[D].
$$

The density supplies two transformed slots and the outside factors supply
the other two in either contraction. Compare [Dupuis and King](../../references/bibliography.md#dupuis-king-1977),
pp. 615–616 (5)–(11), p. 618 (23), p. 620 (41)–(45): their closed-shell D
has unit occupation, hence spin sum $2D$. Density and Fock transform in
opposite orders. Neither open-shell covariance nor a unique AO density
matrix follows from invariance of the diagonal charge density.

Complete occupied copies give invariant projectors since the row rotation
cancels against its transpose. RHF and both UHF Focks thus transform like h;
ROHF closed and open projectors are beta and alpha minus beta. In
[`ROH-EQ-002`](../../formulation/scf/hartree-fock.md#roh-eq-002), factor
$T_g^T SWB T_g$ as $(T_g^T S T_g)(T_g^{-1}W T_g^{-T})(T_g^T B T_g)$;
the middle factor equals W by inverse invariance. Transpose for BWS.
In a closed retained space substitute $T_gX=XA_g$ modulo null functions;
orthogonality turns congruence into commutation. Linear combinations in
fixed X preserve this property in DIIS. The physical residual uses the
original physical operator, not a post-hoc group average.
Each copy-to-copy block is then an intertwiner, zero between inequivalent
species and scalar on complex irreducible rows. This proves row equality.

For conjugate sectors the two multiplicity matrices are conjugates, not
necessarily real. Write one Hermitian block as $A+\mathrm i B$; ordering
real rows first, then imaginary rows, gives

<a id="sym-eq-110"></a>
**Equation `SYM-EQ-110`**

$$
\begin{pmatrix}A&-B\\B&A\end{pmatrix},\qquad A=A^T,\quad B=-B^T.
$$

A nonreal character supplies a turn with nonzero sine. Subtract the cosine
times identity and divide by the sine to get the commuting quarter turn
$(x,y)\mapsto(-y,x)$. Multiplying the four blocks gives this structure;
symmetry gives the transpose constraints. A Hermitian eigenframe and its
conjugate yield equal diagonal spectra and no row coupling in the resulting
real eigenframe. Omitting B in the fixed frame changes the variational problem.
An invariant spin projector has eigenvalues zero or one on whole copies,
so its rank **within each real species** is a multiple of that row dimension.
ROHF requires nested ranges; UHF does not. Repeating every occupied eigenvector across rows
preserves the hypothesis for the next iteration. A determinant may acquire
a sign even when its density is fixed. These arguments do not authorize
partial filling by averaging determinants or prove stability against broken
symmetry or spin purity of UHF. If aufbau must cut a copy, restricting to
commuting orthogonal involutions works because each squares to identity,
is symmetric, and preserves every other one's sign spaces. Simultaneous
diagonalization leaves only real one-dimensional irreducibles. In three
dimensions the diagonal signs form D2h; choosing descent rather than
rejecting aufbau is owner policy, not a consequence of covariance. See the [checks](../../verification/symmetry.md).

<a id="actions-in-a-stored-frame"></a>
## Actions in a stored frame

[`SYM-EQ-009`](../../formulation/symmetry/point-groups.md#sym-eq-009) holds for
exact invariance and an exact frame. Stored matrices satisfy both only nearly.
This section gives the exact replacement, with the
[metric notation](../../formulation/notation.md#metric-notation).

- <a id="sym-as-001"></a>**`SYM-AS-001` (stored data).** $S$ and an operator $O$
  are the stored symmetric matrices, $T_g$ and $X$ any stored real matrices.
  $A_g$ and the products below are exact products of these; the errors of
  computing them come on top ([`SCF-EQ-109`](../scf/hartree-fock.md#scf-eq-109),
  [`SCF-EQ-110`](../scf/hartree-fock.md#scf-eq-110)).

Let $A_g=X^TST_gX$ and $L_g=T_gX-XA_g$, and let
$N_g=T_g^TST_g-S$ be the missing invariance of the stored overlap. Expand
$L_g^TSL_g$ and use $X^TST_gX=A_g$ twice:

<a id="sym-eq-111"></a>
**Equation `SYM-EQ-111`**

$$
A_g^TA_g-I=X^TN_gX+\Delta_X+A_g^T\Delta_XA_g-L_g^TSL_g.
$$

It holds also with dropped modes, and becomes the statement of
[`SYM-EQ-009`](../../formulation/symmetry/point-groups.md#sym-eq-009) for $N_g=0$, $\Delta_X=0$ and
$L_g=0$. At full rank $\Delta_X=0$ alone gives $XX^TS=I$ and so $L_g=0$, for **any** $S$: the
leakage does not see the missing invariance. The first term does. For columns
in the exact retained span

<a id="sym-eq-112"></a>
**Equation `SYM-EQ-112`**

$$
\|X^TN_gX\|_{\mathrm F}\le\|X\|_2^2\|N_g\|_{\mathrm F}
\le(1+\|\Delta_X\|_2)\frac{\|N_g\|_{\mathrm F}}{s_{\min}}.
$$

This bounds **one term** of [`SYM-EQ-111`](#sym-eq-111), the contribution of the missing invariance. If rounding of the
integrals and of the stored $T_g$ leaves $\|N_g\|_{\mathrm F}$ of order $es_{\max}$, this contribution is of order
$e\operatorname{cond}_{\mathrm r}$, and no correction of $X$ removes it. The factor in this order depends on the basis and the group and is not bounded here.
The whole defect also contains $\Delta_X$, $A_g^T\Delta_XA_g$ and the leakage, which need tests of their own. Example: for
$S=I$ in two dimensions, $X$ the first unit vector and $T_g$ the exchange of the two, $N_g=0$ and $\Delta_X=0$, but $A_g=0$ and the defect is $-1$.

*Operators.* For the Fock or another operator put $f=X^TOX$ and
$N_g^{O}=T_g^TOT_g-O$. Insert $XA_g=T_gX-L_g$ into $A_g^TfA_g$:

<a id="sym-eq-113"></a>
**Equation `SYM-EQ-113`**

$$
A_g^TfA_g-f=X^TN_g^{O}X-L_g^TOT_gX-X^TT_g^TOL_g+L_g^TOL_g.
$$

Without leakage only the first term remains, bounded as in
[`SYM-EQ-112`](#sym-eq-112) under the same condition. At full rank with an exact frame $O=SXfX^TS$, hence
$\|O\|_2\le s_{\max}\|f\|_2$: an error of $O$ of order $e\|O\|_2$ appears in the
frame relative to $f$ with the same order $e\operatorname{cond}_{\mathrm r}$. If the $A_g$ are the exact
matrices of a representation, the average of $A_g^TfA_g$ over the group has no
block between inequivalent species. A forbidden block of $f$ is then the
corresponding block of $f-A_g^TfA_g$, averaged, and not larger than the largest of them.

*Projectors.* Let $U$ be the retained transform, square and orthogonal, and $D(g)$ the exact
real representation matrices in the order of its species, rows and copies. Write
$A_g=UD(g)U^T+B_g$. A projector $\Pi=U\pi U^T$ onto whole copies has
$D(g)\pi=\pi D(g)$. Then $UD(g)U^T$ commutes with $\Pi$ because $U^TU=I$, therefore

<a id="sym-eq-114"></a>
**Equation `SYM-EQ-114`**

$$
[A_g,\Pi]=[B_g,\Pi],\qquad \|[A_g,\Pi]\|_{\mathrm F}\le2\|B_g\|_2\|\Pi\|_{\mathrm F}.
$$

The projector is exactly invariant, but the stored action is not exactly a
representation: $\|A_g^TA_g-I\|_2\le2\|B_g\|_2+\|B_g\|_2^2$, so
$B_g$ has at least about half the size of the defect in
[`SYM-EQ-111`](#sym-eq-111). The same $B_g$ enters when partner rows are made
from the first row with the stored actions. For the generators of a
continuous group the products above change, but the argument is the same: the
error of the stored overlap enters as $X^T(\cdot)X$.

These statements explain the scale of the limits in the
[design](../../design/symmetry.md#metric-step). They do not prove those limits.
[`verify_metric.py`](../../../tools/symbolic/verify_metric.py) (CTest `symbolic-metric`)
proves the first two identities for general matrices of small order. For the third it checks one representation and one frame
with a general $A_g$; the proof for all of them is the line above it.

```text
SYM-TR-001

From: definitions of A_g, L_g, N_g and the defect of X
To: SYM-EQ-111
Assumptions: SYM-AS-001; three functions, two columns
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SYM-TR-002

From: SYM-EQ-111 definitions, symmetric O
To: SYM-EQ-113
Assumptions: SYM-AS-001; three functions, two columns
Verification: tools/symbolic/verify_metric.py (exact)
```

```text
SYM-TR-003

From: D(g) pi = pi D(g)
To: SYM-EQ-114 (the identity)
Assumptions: orthogonal U; proved in the text
Verification: tools/symbolic/verify_metric.py (exact, for one rational U, one rational
rotation D repeated on two copies, any symmetric matrix over the copies, general A_g)
```
