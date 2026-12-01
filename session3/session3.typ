// session3.typ
// MPNA: Méthodes et Programmation Numériques Avancées
// M2 CHPS (UVSQ) and M2 Modélisation et simulation avec le calcul haute performance (Université Paris-Saclay)
// Session 3: Eigenvalues, SVD and graphs
//
// Compile from the project root:  make   (or: typst compile --root . session3/session3.typ)
// Figure data (eigenvectors, PageRank) computed with NumPy: session3/figures.json

#import "../common/mpna.typ": *

#show: mpna-slides.with(
  session: 3,
  subtitle: [Eigenvalues, SVD and graphs],
  date: "9 December 2026",
  topics: [Power iteration #sym.dot.c Lanczos and Arnoldi #sym.dot.c Dense eigensolvers #sym.dot.c SVD and randomized SVD #sym.dot.c Graph Laplacian and Fiedler vector #sym.dot.c Partitioning #sym.dot.c PageRank],
)



// ----------------------------------------------------------------------
// Figures
// ----------------------------------------------------------------------

// Power method, geometric view: images of the unit circle by A^k, scaled by 1/lambda_1^k.
// A = [[2, 0.6], [0.6, 1.2]] (symmetric): lambda_1 ~ 2.32, lambda_2 ~ 0.88.
#let pm-a = ((2.0, 0.6), (0.6, 1.2))
#let pm-apply(v) = (
  pm-a.at(0).at(0) * v.at(0) + pm-a.at(0).at(1) * v.at(1),
  pm-a.at(1).at(0) * v.at(0) + pm-a.at(1).at(1) * v.at(1),
)
#let pm-eig = {
  let (a, b, d) = (pm-a.at(0).at(0), pm-a.at(0).at(1), pm-a.at(1).at(1))
  let disc = calc.sqrt(calc.pow(a - d, 2) + 4 * b * b)
  let l1 = (a + d + disc) / 2
  let l2 = (a + d - disc) / 2
  // eigenvector of l1: (b, l1 - a), normalized
  let (x, y) = (b, l1 - a)
  let r = calc.sqrt(x * x + y * y)
  (l1: l1, l2: l2, q1: (x / r, y / r), q2: (-y / r, x / r))
}
#let pm-panel(k, size: 1.8) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let e = pm-eig
  let scale = calc.pow(e.l1, -k) * size
  let image(v) = {
    let w = v
    for _ in range(k) { w = pm-apply(w) }
    (w.at(0) * scale, w.at(1) * scale)
  }
  // frame and eigen-directions
  rect((-1.15 * size, -1.15 * size), (1.15 * size, 1.15 * size), stroke: none)
  for q in (e.q1, e.q2) {
    line((-1.1 * size * q.at(0), -1.1 * size * q.at(1)), (1.1 * size * q.at(0), 1.1 * size * q.at(1)),
      stroke: (paint: luma(160), dash: "dashed", thickness: 0.7pt))
  }
  // unit circle (reference) and its image
  if k > 0 { circle((0, 0), radius: size, stroke: 0.6pt + luma(200)) }
  let pts = range(0, 121).map(i => {
    let t = 2 * calc.pi * i / 120
    image((calc.cos(t), calc.sin(t)))
  })
  line(..pts, close: true, stroke: 1.6pt + mpna-dark, fill: mpna-dark.transparentize(88%))
  // one starting vector and its normalized iterate x_k = A^k x_0 / ||A^k x_0||
  let x0 = (calc.cos(100deg), calc.sin(100deg))
  let xk = image(x0)
  let r = calc.sqrt(xk.at(0) * xk.at(0) + xk.at(1) * xk.at(1))
  line((0, 0), (xk.at(0) / r * size, xk.at(1) / r * size), stroke: 2pt + mpna-orange,
    mark: (end: ">", fill: mpna-orange))
  content((0, -1.45 * size), text(size: 15pt)[$k = #k$])
})

// Gershgorin disks of a 4 x 4 non-symmetric matrix, with its eigenvalues (computed with NumPy).
#let gersh-a = ((6.0, 1.0, 0.5, 0.0), (0.6, 2.5, -0.8, 0.4), (0.2, 1.2, 1.5, 0.3), (0.5, 0.0, 0.6, -2.0))
#let gersh-eig = ((6.1940, 0.0), (1.9147, 0.8520), (1.9147, -0.8520), (-2.0234, 0.0))
#let gersh-figure = cetz.canvas(length: 1.05cm, {
  import cetz.draw: *
  let colors = (rgb("#eb811b"), rgb("#3b7dd8"), rgb("#2a9d8f"), rgb("#8e5bb5"))
  line((-3.6, 0), (8.0, 0), stroke: 0.6pt + luma(140), mark: (end: ">"))
  line((0, -2.4), (0, 2.4), stroke: 0.6pt + luma(140), mark: (end: ">"))
  content((8.0, -0.35), text(size: 12pt)[Re])
  content((0.45, 2.4), text(size: 12pt)[Im])
  for t in range(-3, 8) {
    if t != 0 {
      line((t, -0.08), (t, 0.08), stroke: 0.6pt + luma(140))
      content((t, -0.38), text(size: 10pt, fill: luma(110), str(t)))
    }
  }
  for (i, row) in gersh-a.enumerate() {
    let c = row.at(i)
    let r = row.enumerate().filter(((j, v)) => j != i).map(((j, v)) => calc.abs(v)).sum()
    circle((c, 0), radius: r, fill: colors.at(i).transparentize(80%), stroke: 1.2pt + colors.at(i))
    circle((c, 0), radius: 0.05, fill: colors.at(i), stroke: none)
    content((c, r + 0.3), text(size: 11pt, fill: colors.at(i))[$D_#(i + 1)$])
  }
  for (re, im) in gersh-eig {
    line((re - 0.12, im - 0.12), (re + 0.12, im + 0.12), stroke: 1.8pt + mpna-dark)
    line((re - 0.12, im + 0.12), (re + 0.12, im - 0.12), stroke: 1.8pt + mpna-dark)
  }
})

// Spectrum of the 2D Poisson matrix (m = 12): eigenvalues on a line.
#let poisson-spectrum(m: 12, width: 22cm) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let h = 1.0 / (m + 1)
  let sx = width / 1cm / 8.0
  line((0, 0), (8 * sx, 0), stroke: 0.8pt + luma(120))
  for t in range(0, 9) {
    line((t * sx, -0.12), (t * sx, 0.12), stroke: 0.8pt + luma(120))
    content((t * sx, -0.5), text(size: 13pt, str(t)))
  }
  for p in range(1, m + 1) {
    for q in range(1, m + 1) {
      let lam = 4 - 2 * calc.cos(p * calc.pi * h) - 2 * calc.cos(q * calc.pi * h)
      line((lam * sx, 0.18), (lam * sx, 0.75), stroke: 0.7pt + mpna-dark)
    }
  }
  let lmax = 4 + 4 * calc.cos(calc.pi * h)
  let lmin = 4 - 4 * calc.cos(calc.pi * h)
  content((lmax * sx, 1.15), text(size: 13pt, fill: mpna-orange)[$lambda_max$])
  content((lmin * sx, 1.15), text(size: 13pt, fill: mpna-orange)[$lambda_min$])
})

// SVD, geometric view: unit circle -> V^T -> Sigma -> U, for a non-symmetric 2x2 matrix.
#let svd-a = ((1.2, 0.9), (-0.4, 0.8))
#let svd2 = {
  let ((a, b), (c, d)) = svd-a
  // A^T A = [[p, q], [q, r]]
  let p = a * a + c * c
  let q = a * b + c * d
  let r = b * b + d * d
  let disc = calc.sqrt(calc.pow(p - r, 2) + 4 * q * q)
  let l1 = (p + r + disc) / 2
  let l2 = (p + r - disc) / 2
  let (x, y) = (q, l1 - p)
  let n = calc.sqrt(x * x + y * y)
  let v1 = (x / n, y / n)
  let v2 = (-v1.at(1), v1.at(0)) // V is a rotation
  let s1 = calc.sqrt(l1)
  let s2 = calc.sqrt(l2)
  let av(v) = (a * v.at(0) + b * v.at(1), c * v.at(0) + d * v.at(1))
  let u1 = av(v1).map(t => t / s1)
  let u2 = av(v2).map(t => t / s2)
  (s1: s1, s2: s2, v1: v1, v2: v2, u1: u1, u2: u2)
}
#let svd-figure = cetz.canvas(length: 1.3cm, {
  import cetz.draw: *
  let S = svd2
  let dot(x, y) = x.at(0) * y.at(0) + x.at(1) * y.at(1)
  // the four stages, as maps from the unit circle
  let stages = (
    x => x,                                                     // x
    x => (dot(S.v1, x), dot(S.v2, x)),                          // V^T x
    x => (S.s1 * dot(S.v1, x), S.s2 * dot(S.v2, x)),            // Sigma V^T x
    x => {                                                      // U Sigma V^T x = A x
      let (y1, y2) = (S.s1 * dot(S.v1, x), S.s2 * dot(S.v2, x))
      (y1 * S.u1.at(0) + y2 * S.u2.at(0), y1 * S.u1.at(1) + y2 * S.u2.at(1))
    },
  )
  let labels = ([unit circle], [$V^T x$: rotate], [$Sigma V^T x$: stretch], [$U Sigma V^T x = A x$: rotate])
  let ops = ($V^T$, $Sigma$, $U$)
  let step = 5.0
  for (i, f) in stages.enumerate() {
    let o = i * step
    let P(v) = { let w = f(v); (o + w.at(0), w.at(1)) }
    line((o - 1.9, 0), (o + 1.9, 0), stroke: 0.5pt + luma(200))
    line((o, -1.9), (o, 1.9), stroke: 0.5pt + luma(200))
    let pts = range(0, 121).map(j => {
      let t = 2 * calc.pi * j / 120
      P((calc.cos(t), calc.sin(t)))
    })
    line(..pts, close: true, stroke: 1.6pt + mpna-dark, fill: mpna-dark.transparentize(88%))
    line((o, 0), P(S.v1), stroke: 2pt + mpna-orange, mark: (end: ">", fill: mpna-orange))
    line((o, 0), P(S.v2), stroke: 2pt + rgb("#3b7dd8"), mark: (end: ">", fill: rgb("#3b7dd8")))
    content((o, -2.35), text(size: 14pt, labels.at(i)))
    if i < 3 {
      line((o + 2.0, 0.25), (o + step - 2.0, 0.25), stroke: 1pt + luma(110), mark: (end: ">"))
      content((o + step / 2, 0.75), text(size: 16pt, ops.at(i)))
    }
  }
})


#let mpna-blue = rgb("#3b7dd8")
#let figdata = json("figures.json")

// colour of a value in [-1, 1]: blue -> white -> orange
#let diverging(t) = {
  let t = calc.max(-1.0, calc.min(1.0, t))
  if t < 0 { color.mix((mpna-blue, -t * 100%), (white, (1 + t) * 100%)) }
  else { color.mix((mpna-orange, t * 100%), (white, (1 - t) * 100%)) }
}

// ----------------------------------------------------------------------
// Figures
// ----------------------------------------------------------------------

// The small 8-vertex graph; `fill` maps a vertex to a colour, `labels` to text.
#let small-graph(vcolor: i => white, labels: i => str(i), scale: 1.6cm, radius: 0.32) = cetz.canvas(length: scale, {
  import cetz.draw: *
  let g = figdata.small
  for (i, j) in g.edges {
    line(g.pos.at(i), g.pos.at(j), stroke: 1.2pt + luma(110))
  }
  for (i, p) in g.pos.enumerate() {
    circle(p, radius: radius, fill: vcolor(i), stroke: 1pt + mpna-dark)
    content(p, text(size: 12pt, labels(i)))
  }
})

#let small-adjacency = {
  let g = figdata.small
  let n = g.pos.len()
  let A = range(n).map(i => range(n).map(j => 0))
  for (i, j) in g.edges { A.at(i).at(j) = 1; A.at(j).at(i) = 1 }
  A
}

#let show-matrix(M, size: 16pt) = {
  set text(size: size)
  math.mat(..M.map(row => row.map(v => if v == 0 { text(fill: luma(170))[$0$] } else { $#v$ })))
}

// Spectral drawing of the grid with a hole: left the mesh, right (v2, v3).
#let holed-figure(which: "pos") = cetz.canvas(length: 1.15cm, {
  import cetz.draw: *
  let g = figdata.holed
  let P = if which == "pos" { g.pos.map(p => (p.at(0) * 0.42, p.at(1) * 0.42)) } else { g.spec.map(p => (p.at(0) * 2.9, p.at(1) * 2.9)) }
  for (i, j) in g.edges { line(P.at(i), P.at(j), stroke: 0.8pt + mpna-dark) }
  for p in P { circle(p, radius: 0.045, fill: mpna-orange, stroke: none) }
})

// Rectangular grid coloured by its Fiedler vector cos(pi (i + 1/2) / mx), with the median cut.
#let grid-fiedler(mx: 16, my: 8, h: 0.62) = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  for i in range(mx) {
    for j in range(my) {
      let v = calc.cos(calc.pi * (i + 0.5) / mx)
      if i + 1 < mx { line((i * h, j * h), ((i + 1) * h, j * h), stroke: 0.6pt + luma(150)) }
      if j + 1 < my { line((i * h, j * h), (i * h, (j + 1) * h), stroke: 0.6pt + luma(150)) }
    }
  }
  for i in range(mx) {
    for j in range(my) {
      let v = -calc.cos(calc.pi * (i + 0.5) / mx)
      circle((i * h, j * h), radius: 0.16, fill: diverging(v), stroke: 0.4pt + luma(120))
    }
  }
  let xc = (mx / 2 - 0.5) * h
  line((xc, -0.4), (xc, (my - 1) * h + 0.4), stroke: (paint: mpna-dark, thickness: 2pt, dash: "dashed"))
  content((xc, -0.75), text(size: 13pt)[cut: #my edges])
})

// BFS levels on the small graph
#let bfs-levels = (0, 1, 1, 2, 3, 4, 4, 5)

// Multilevel partitioning: V-cycle of graph sizes.
#let multilevel-figure = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let levels = (5.0, 3.4, 2.2, 1.3)
  let xs = (0, 1.9, 3.8, 5.7)
  // coarsening (left, going down) and uncoarsening (right, going up)
  for (k, w) in levels.enumerate() {
    let y = -k * 1.25
    let xl = k * 1.15
    let xr = 9.6 - k * 1.15
    rect((xl - w / 4, y - 0.35), (xl + w / 4, y + 0.35), fill: mpna-blue.transparentize(75%), stroke: 0.8pt + mpna-blue, radius: 0.1)
    if k < levels.len() - 1 {
      rect((xr - w / 4, y - 0.35), (xr + w / 4, y + 0.35), fill: mpna-orange.transparentize(70%), stroke: 0.8pt + mpna-orange, radius: 0.1)
      line((xl + 0.2, y - 0.4), (xl + 1.0, y - 0.85), mark: (end: ">"), stroke: 0.9pt)
      line((xr - 1.0, y - 0.85), (xr - 0.2, y - 0.4), mark: (end: ">"), stroke: 0.9pt)
    }
  }
  let yb = -3 * 1.25
  rect((4.8 - 0.4, yb - 0.35), (4.8 + 0.4, yb + 0.35), fill: mpna-orange.transparentize(40%), stroke: 0.8pt + mpna-orange, radius: 0.1)
  line((3.45 + 0.35, yb), (4.4, yb), mark: (end: ">"), stroke: 0.9pt)
  line((5.2, yb), (5.95, yb), mark: (end: ">"), stroke: 0.9pt)
  content((1.2, 0.85), text(size: 13pt, fill: mpna-blue)[coarsen (matching)])
  content((8.4, 0.85), text(size: 13pt, fill: mpna-orange)[uncoarsen + refine (FM)])
  content((4.8, yb - 0.85), text(size: 13pt)[initial partition])
})

// Nested dissection of a square: separators at 3 levels.
#let nd-figure = cetz.canvas(length: 1cm, {
  import cetz.draw: *
  let s = 4.2
  rect((0, 0), (s, s), stroke: 1pt + mpna-dark, fill: luma(245))
  line((s / 2, 0), (s / 2, s), stroke: 3pt + mpna-orange)
  line((0, s / 2), (s / 2, s / 2), stroke: 2pt + mpna-blue)
  line((s / 2, s / 2), (s, s / 2), stroke: 2pt + mpna-blue)
  for (x0, y0) in ((0, 0), (0, s / 2), (s / 2, 0), (s / 2, s / 2)) {
    line((x0 + s / 4, y0), (x0 + s / 4, y0 + s / 2), stroke: 1pt + luma(110))
  }
  content((s / 2 + 0.35, s + 0.3), text(size: 12pt, fill: mpna-orange)[$S_1$])
  content((-0.35, s / 2), text(size: 12pt, fill: mpna-blue)[$S_2$])
})

// PageRank toy graph: node radius grows with the score.
#let pagerank-figure = cetz.canvas(length: 1.7cm, {
  import cetz.draw: *
  let g = figdata.pagerank
  let rad(i) = 0.22 + 0.9 * g.rank.at(i)
  for (i, j) in g.edges {
    let (p, q) = (g.pos.at(i), g.pos.at(j))
    let d = (q.at(0) - p.at(0), q.at(1) - p.at(1))
    let l = calc.sqrt(d.at(0) * d.at(0) + d.at(1) * d.at(1))
    let u = (d.at(0) / l, d.at(1) / l)
    let a = (p.at(0) + u.at(0) * rad(i), p.at(1) + u.at(1) * rad(i))
    let b = (q.at(0) - u.at(0) * (rad(j) + 0.05), q.at(1) - u.at(1) * (rad(j) + 0.05))
    line(a, b, stroke: 1pt + luma(100), mark: (end: ">", fill: luma(100), scale: 0.8))
  }
  for (i, p) in g.pos.enumerate() {
    circle(p, radius: rad(i), fill: color.mix((mpna-orange, g.rank.at(i) * 250%), (white, 100%)), stroke: 1pt + mpna-dark)
    content(p, text(size: 13pt)[#calc.round(g.rank.at(i), digits: 2)])
  }
})

// ======================================================================
// Recap
// ======================================================================

#slide(title: [Last session, and today])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Session 2: sparse matrices]
    - COO (coordinate) to build, CSR (compressed sparse row) to compute
    - SpMV (sparse matrix--vector product) is memory-bound: $I < 1\/6$, measure in GB/s
    - Ordering and NUMA (non-uniform memory access) matter],
    [#colhead[Today: $A x = lambda x$, and graphs]
    - Why we need eigenvalues
    - Methods that only use $v |-> A v$: power iteration, Lanczos, Arnoldi --- *your SpMV*
    - Dense methods: the QR algorithm, #sw("LAPACK") (Linear Algebra PACKage)
    - The SVD (singular value decomposition) and its randomized version
    - Graphs as sparse matrices: the Laplacian, partitioning, PageRank],
  )
  #v(0.6em)
  #note[Lab 3 builds Lanczos on top of your Lab 2 code, then uses it on graphs. The Krylov solvers of session 6 reuse it.]
]

// ======================================================================
// Part 1 -- Why eigenvalues
// ======================================================================

= Why eigenvalues?

#slide(title: [Where eigenvalue problems come from])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Physics & engineering]
    - Vibration modes: $K x = omega^2 M x$ (generalized problem)
    - Buckling, stability of a steady state: eigenvalues of the Jacobian
    - Quantum mechanics: time-independent *Schrödinger equation* $H psi = E psi$, ground state = smallest eigenvalue],
    [#colhead[Data & graphs]
    - PCA (principal component analysis): eigenvectors of the covariance matrix = SVD of the data
    - PageRank: dominant eigenvector of a stochastic matrix
    - Spectral clustering / partitioning: Laplacian eigenvectors (later today)],
  )
  #v(0.5em)
  #note[Also *inside* numerical methods: the convergence of relaxation (session 6), CG (conjugate gradient, 6) and multigrid (7) is governed by eigenvalues and the condition number $kappa = lambda_max \/ lambda_min$.]
]

#slide(title: [Basics])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Symmetric $A = A^T$]
    - Real eigenvalues, orthonormal eigenvectors: $A = Q Lambda Q^T$
    - *Well-conditioned* (Weyl): for any symmetric perturbation $delta A$ (rounding, noise...)
      $ |lambda_i (A + delta A) - lambda_i (A)| <= norm(delta A)_2 $
    - Rayleigh quotient $r(x) = (x^T A x) \/ (x^T x) in [lambda_min, lambda_max]$],
    [#colhead[General $A$]
    - Complex eigenvalues, maybe no eigenvector basis
    - Schur form $A = Q T Q^*$, $T$ triangular, $Q$ unitary --- always exists
    - Eigenvalues of *non-normal* matrices can be very sensitive (Bauer--Fike): for $A = X Lambda X^(-1)$ and $tilde(lambda)$ an eigenvalue of $A + delta A$
      $ min_i |tilde(lambda) - lambda_i| <= kappa(X) norm(delta A)_2 $],
  )
  #v(0.5em)
  #note[Never compute eigenvalues as roots of $det(A - lambda I)$: no finite formula for $n >= 5$ (Abel), and the roots are terribly ill-conditioned. *All* eigensolvers are iterative.]
]

#slide(title: [Gershgorin disks: where can the eigenvalues be?])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.2em,
    align: horizon,
    [
      #gersh-figure
      #v(0.2em)
      #align(center, text(size: 15pt)[$A = mat(6, 1, 0.5, 0; 0.6, 2.5, -0.8, 0.4; 0.2, 1.2, 1.5, 0.3; 0.5, 0, 0.6, -2)$ #h(0.6em) #text(fill: luma(110))[#sym.times : eigenvalues]])
    ],
    [
      #set text(size: 17pt)
      *Theorem* (Gershgorin, 1931): every eigenvalue of $A$ lies in the union of the disks
      $ D_i = \{ z in CC : |z - a_(i i)| <= r_i \}, quad r_i = sum_(j eq.not i) |a_(i j)| $
      - A connected group of $k$ disks contains exactly $k$ eigenvalues (here: 1, 2 and 1)
      - Same with columns ($A^T$ has the same eigenvalues)
      - Free: $O("nnz")$, no factorization
      #colhead[Uses in this course]
      - Bounds on the spectrum: 2D Poisson in $[0, 8]$; Laplacian $lambda_max <= 2 d_max$ (later today)
      - Strict diagonal dominance $|a_(i i)| > r_i$ #sym.arrow.r.double.long $0 in.not$ disks #sym.arrow.r.double.long $A$ invertible; Jacobi converges (session 6)
    ],
  )
]

#slide(title: [Two very different problems])[
  #set text(size: 18pt)
  #data-table(
    size: 18pt,
    columns: (auto, 1fr, 1fr),
    align: (left, left, left),
    [], [*All* eigenpairs], [*A few* eigenpairs],
    [Matrix], [dense, $n lt.tilde 10^4$--$10^5$], [sparse or implicit, $n$ up to $10^9$],
    [Access], [all entries, transformed in place], [only $v |-> A v$ (or a solve)],
    [Method], [reduction + QR algorithm, divide & conquer], [power, Lanczos, Arnoldi, LOBPCG, Davidson],
    [Cost], [$O(n^3)$ flops, $O(n^2)$ memory], [$k$ SpMV + $O(n k^2)$ orthogonalization],
    [Software], [#sw("LAPACK"), #sw("ScaLAPACK"), #sw("ELPA"), #sw("MAGMA")], [#sw("ARPACK"), #sw("SLEPc"), #sw("PRIMME"), #sw("Anasazi")],
  )
  #v(0.4em)
  #muted[Spectrum of 2D Poisson ($m = 12$, $n = 144$): typical case where we want only the extremes.]
  #align(center, poisson-spectrum(width: 20cm))
]

#slide(title: [Geometric view of the power method])[
  #set text(size: 17pt)
  #align(center, grid(
    columns: 4,
    gutter: 1.2em,
    pm-panel(0), pm-panel(1), pm-panel(2), pm-panel(3),
  ))
  #v(-0.2em)
  #align(center)[#muted[Image of the unit circle by $A^k$, rescaled by $1\/lambda_1^k$, for $A = mat(2, 0.6; 0.6, 1.2)$: $lambda_1 approx #calc.round(pm-eig.l1, digits: 2)$, $lambda_2 approx #calc.round(pm-eig.l2, digits: 2)$. Dashed: eigenvectors $q_1$, $q_2$.]]
  #v(0.2em)
  - $A$ maps the unit circle to an *ellipse*: for symmetric $A$, its axes are the eigenvectors, its semi-axes $|lambda_1|$ and $|lambda_2|$
  - $A^k$: semi-axes $|lambda_1|^k$ and $|lambda_2|^k$ #sym.arrow.r after rescaling, the ellipse flattens like $|lambda_2 \/ lambda_1|^k$ onto the line of $q_1$
  - So *every* starting vector turns towards $q_1$ (orange: $x_k = A^k x_0 \/ norm(A^k x_0)$): this is the power iteration
  #muted[For a general matrix the axes of the ellipse are the *singular* vectors --- see the SVD at the end of the session.]
]

// ======================================================================
// Part 2 -- Power iteration
// ======================================================================

= Power iteration and its variants

#slide(title: [Power iteration])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    [
      #algo(title: [Power iteration])[
        + $x <- x_0 \/ norm(x_0)_2$
        + *for* $k = 1, 2, dots.h$ *do*
          + $y <- A x$ #cmt[SpMV]
          + $lambda <- x^T y$ #cmt[Rayleigh quotient]
          + *if* $norm(y - lambda x)_2 <= "tol" dot |lambda|$ *then stop*
          + $x <- y \/ norm(y)_2$
        + *end*
      ]
    ],
    [
      #set text(size: 17pt)
      Write $x_0 = sum_i c_i q_i$; then
      $ A^k x_0 = lambda_1^k (c_1 q_1 + sum_(i >= 2) c_i (lambda_i / lambda_1)^k q_i) $
      - Converges to $q_1$ if $|lambda_1| > |lambda_2|$ and $c_1 eq.not 0$
      - Error on $x$: $O(|lambda_2 \/ lambda_1|^k)$; on the Rayleigh quotient (symmetric): $O(|lambda_2 \/ lambda_1|^(2k))$
      - Cost per iteration: 1 SpMV + a few vector operations
    ],
  )
  #v(0.4em)
  #note[2D Poisson: $lambda_2 \/ lambda_1 = 1 - O(h^2)$ #sym.arrow.r $O(m^2)$ iterations. PageRank uses it because the damping factor guarantees $|lambda_2| <= 0.85$.]
]

#slide(title: [Shifts and inverse iteration])[
  #set text(size: 18pt)
  - *Shift*: $A - sigma I$ has the same eigenvectors, eigenvalues $lambda_i - sigma$ --- can improve the ratio, but only a little
  - *Inverse iteration*: power method on $(A - sigma I)^(-1)$ #sym.arrow.r converges to the eigenvalue *closest to $sigma$*, rate $|lambda - sigma| \/ |lambda' - sigma|$
    - Each iteration = a linear solve: factorize $A - sigma I$ once (sessions 4--5), or an iterative solver (sessions 6--7)
    - *Shift-and-invert* is the standard way to get interior eigenvalues
  - *Rayleigh quotient iteration*: $sigma_k = r(x_k)$ at each step #sym.arrow.r cubic convergence for symmetric $A$, but a new factorization every step
  - *Subspace iteration*: power method on a block $X in RR^(n times p)$, re-orthonormalized by QR (session 4) #sym.arrow.r $p$ eigenpairs, SpMM (sparse matrix #sym.times block of vectors) instead of SpMV
]

// ======================================================================
// Part 3 -- Krylov
// ======================================================================

= Krylov subspace methods

#slide(title: [Krylov subspaces])[
  #set text(size: 18pt)
  $ cal(K)_k (A, v) = "span"{v, A v, A^2 v, dots.h, A^(k-1) v} $

  #v(0.3em)
  - The power method only keeps the last vector $A^(k-1) v$; Krylov methods use the *whole* subspace
  - Any $x in cal(K)_k$ is $p(A) v$ with $p$ a polynomial of degree $< k$: power iteration uses $p(t) = t^(k-1)$, Krylov methods pick the *best* polynomial
  - *Rayleigh--Ritz*: with $V_k$ an orthonormal basis of $cal(K)_k$, the eigenpairs of the small matrix $V_k^T A V_k$ (the *Ritz values* and vectors) approximate those of $A$
  #v(0.4em)
  #note[Same subspace, same tools for linear systems: CG and GMRES (generalized minimal residual) are Krylov methods (session 6).]
]

#slide(title: [Arnoldi (general matrices)])[
  #grid(
    align: top,
    columns: (1.05fr, 1fr),
    gutter: 1.4em,
    [
      #algo(title: [Arnoldi])[
        + $v_1 <- v \/ norm(v)_2$
        + *for* $j = 1, dots.h, k$ *do*
          + $w <- A v_j$ #cmt[SpMV]
          + *for* $i = 1, dots.h, j$ *do* #cmt[Gram--Schmidt]
            + $h_(i j) <- v_i^T w$
            + $w <- w - h_(i j) v_i$
          + *end*
          + $h_(j+1, j) <- norm(w)_2$
          + $v_(j+1) <- w \/ h_(j+1, j)$
        + *end*
      ]
    ],
    [
      #set text(size: 17pt)
      $ A V_k = V_(k+1) overline(H)_k = V_k H_k + h_(k+1,k) v_(k+1) e_k^T $
      - $H_k = V_k^T A V_k$: $k times k$ *upper Hessenberg*
      - Ritz values = eigenvalues of $H_k$ (dense, small: #sw("LAPACK"))
      - Cost: $k$ SpMV + $O(n k^2)$ for Gram--Schmidt
      - Memory: $k + 1$ vectors of size $n$ #sym.arrow.r *restarts* needed
    ],
  )
]

#slide(title: [Lanczos (symmetric matrices)])[
  #grid(
    align: top,
    columns: (1.05fr, 1fr),
    gutter: 1.4em,
    [
      #algo(title: [Lanczos])[
        + $v_0 <- v \/ norm(v)_2$, $quad beta_(-1) <- 0$
        + *for* $j = 0, dots.h, k - 1$ *do*
          + $w <- A v_j - beta_(j-1) v_(j-1)$ #cmt[SpMV]
          + $alpha_j <- w^T v_j$
          + $w <- w - alpha_j v_j$
          + $beta_j <- norm(w)_2$
          + $v_(j+1) <- w \/ beta_j$
        + *end*
      ]
    ],
    [
      #set text(size: 17pt)
      - $A$ symmetric #sym.arrow.r $H_k$ symmetric *and* Hessenberg #sym.arrow.r *tridiagonal* $T_k$
      - Orthogonality to $v_0 dots.h v_(j-2)$ is automatic: a *three-term recurrence*
      - Cost per step: 1 SpMV + 2 dots + 3 axpy; memory: 3 vectors (if the eigenvectors are not needed)
      - Ritz values: eigenvalues of $T_k$ --- bisection, QR, $O(k)$ to $O(k^2)$
    ],
  )
  #v(0.4em)
  #note[Lanczos (1950). The same recurrence gives CG for $A x = b$ (session 6).]
]

#slide(title: [Convergence])[
  #set text(size: 18pt)
  - *Extreme* eigenvalues converge first, well-separated ones fastest (Kaniel--Paige--Saad bounds)
  - The error behaves like $1 \/ T_k (1 + 2 gamma)^2$ with $T_k$ a Chebyshev polynomial and $gamma$ the relative gap: roughly $e^(-4 k sqrt(gamma))$ instead of $e^(-2 k gamma)$ for the power method
  - 2D Poisson: $gamma = O(h^2)$ #sym.arrow.r $O(m)$ Lanczos steps instead of $O(m^2)$ power iterations
  - Interior eigenvalues converge slowly #sym.arrow.r shift-and-invert, or polynomial filtering

  #v(0.4em)
  #note[*Square root* of the gap: the same $sqrt(kappa)$ you will meet for CG (session 6).]
]

#slide(title: [The catch: loss of orthogonality])[
  #set text(size: 18pt)
  - In floating point, the $v_j$ *lose orthogonality* --- not gradually, but exactly when a Ritz value converges (Paige, 1971--1980)
  - The converged eigenvalue then reappears: *ghost* copies of $lambda_max$ among the Ritz values
  - Remedies:
    - *Full* re-orthogonalization: Gram--Schmidt against all $v_i$ --- $O(n k^2)$ flops, $n k$ memory
    - *Selective / partial* re-orthogonalization: only when needed (Parlett & Scott, Simon)
    - *Restarts*: keep $k$ small, compress the basis and start again
  #v(0.3em)
  #muted[You will observe both phenomena in Lab 3.]
]

#slide(title: [Restarting and libraries])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Restarted methods]
    - *Implicitly restarted* Arnoldi/Lanczos (Sorensen, 1992): filter out unwanted directions with shifted QR steps on $H_k$ --- #sw("ARPACK")
    - *Krylov--Schur* (Stewart, 2001): same idea, simpler and more robust --- #sw("SLEPc") default
    - *LOBPCG* (Knyazev, 2001): block, preconditioned, 3-term --- great with a good preconditioner
    - Davidson / Jacobi--Davidson: expand the basis with approximate solves],
    [#colhead[Software]
    - ARPACK-ng --- `scipy.sparse.linalg.eigsh`, MATLAB `eigs`
    - #sw("SLEPc") (on top of #sw("PETSc"), MPI: message passing interface)
    - #sw("PRIMME"), #sw("Anasazi") (#sw("Trilinos"))
    - GPU (graphics processing unit): #sw("MAGMA"), #sw("cuSOLVER") (dense)
    #v(0.4em)
    #colhead[Typical call]
    #text(size: 16pt)[`eigsh(A, k=10, which="SA")` or `sigma=0` for shift-and-invert]],
  )
]

// ======================================================================
// Part 4 -- Dense eigensolvers
// ======================================================================

= Dense eigensolvers

#slide(title: [The QR algorithm])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    [
      #algo(title: [QR algorithm (with shifts)])[
        + $A_0 <- A$
        + *for* $k = 0, 1, 2, dots.h$ *do*
          + choose a shift $sigma_k$
          + $Q_k R_k <- A_k - sigma_k I$ #cmt[QR factorization]
          + $A_(k+1) <- R_k Q_k + sigma_k I$
        + *end*
      ]
      #set text(size: 17pt)
      - $A_(k+1) = Q_k^T A_k Q_k$: similar, same eigenvalues
      - Converges to (quasi-)triangular Schur form
      - Equivalent to subspace iteration on *all* vectors at once
    ],
    [
      #set text(size: 17pt)
      #colhead[Making it practical (Francis, Kublanovskaya, 1961)]
      - *First reduce* to Hessenberg (or tridiagonal if symmetric) by Householder similarities: $O(n^3)$, once
      - QR steps on a Hessenberg matrix: $O(n^2)$; tridiagonal: $O(n)$
      - *Shifts* (Wilkinson, Francis double shift) #sym.arrow.r fast local convergence
      - *Deflation*: split when a subdiagonal entry is negligible
      #muted[QR factorization $A = Q R$ ($Q$ orthogonal, $R$ upper triangular): session 4.]
    ],
  )
]

#slide(title: [Dense eigensolvers in practice])[
  #set text(size: 18pt)
  #data-table(
    size: 17pt,
    columns: (auto, auto, 1fr),
    align: (left, left, left),
    [Problem], [#sw("LAPACK")], [Algorithm],
    [Symmetric], [`dsyev`], [tridiagonal reduction + implicit QR],
    [Symmetric], [`dsyevd`], [... + divide & conquer (faster with eigenvectors)],
    [Symmetric], [`dsyevr`], [... + MRRR (multiple relatively robust representations), subsets of eigenpairs],
    [General], [`dgeev`], [Hessenberg reduction + Francis double-shift QR],
    [SVD], [`dgesvd`, `dgesdd`], [bidiagonalization + QR / divide & conquer],
  )
  #v(0.4em)
  - The *reduction* dominates and is BLAS-2 bound (Basic Linear Algebra Subprograms level 2, matrix--vector: memory-bound like GEMV)
  - *Two-stage* reduction: dense #sym.arrow.r band (BLAS-3, GEMM: general matrix--matrix product) #sym.arrow.r tridiagonal #sym.arrow.r used by #sw("ELPA"), #sw("MAGMA"), #sw("PLASMA") for performance
  - #sw("NumPy"): `np.linalg.eigh` (symmetric), `np.linalg.eig`, `np.linalg.svd`
]

// ======================================================================
// Part 5 -- SVD
// ======================================================================

= The singular value decomposition

#slide(title: [SVD])[
  #set text(size: 18pt)
  $ A = U Sigma V^T, quad U in RR^(m times m), V in RR^(n times n) "orthogonal", quad Sigma = "diag"(sigma_1 >= sigma_2 >= dots.h >= 0) $

  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Properties]
    - Exists for *every* matrix, also rectangular
    - $sigma_i^2$ = eigenvalues of $A^T A$; $V$ = its eigenvectors
    - $norm(A)_2 = sigma_1$, $kappa_2 (A) = sigma_1 \/ sigma_n$, rank = number of $sigma_i > 0$],
    [#colhead[Do not form $A^T A$!]
    - It squares the condition number: $kappa(A^T A) = kappa(A)^2$
    - Small singular values are lost in rounding
    - Work with $A$: bidiagonalization (dense), Golub--Kahan--Lanczos (sparse, uses $A v$ and $A^T u$)],
  )
]

#slide(title: [Geometric view of the SVD])[
  #set text(size: 17pt)
  #align(center, svd-figure)
  #v(0.2em)
  #align(center)[#muted[$A = mat(1.2, 0.9; -0.4, 0.8)$: $sigma_1 approx #calc.round(svd2.s1, digits: 2)$, $sigma_2 approx #calc.round(svd2.s2, digits: 2)$. Orange: $v_1 |-> sigma_1 u_1$; blue: $v_2 |-> sigma_2 u_2$.]]
  - *Every* matrix maps the unit circle (sphere) to an ellipse (ellipsoid): rotate, stretch along the axes, rotate
  - $A v_i = sigma_i u_i$: right singular vectors $v_i$ are sent to the *axes* $u_i$ of the ellipse, semi-axes $sigma_i$
  - $norm(A)_2 = sigma_1$ (longest semi-axis), $kappa_2 (A) = sigma_1 \/ sigma_n$ (how flat the ellipse is)
  #muted[Symmetric case: the axes are the eigenvectors (geometric view of the power method). Here $A$ is not symmetric, its eigenvectors are not the axes.]
]

#slide(title: [Low-rank approximation])[
  #set text(size: 18pt)
  *Eckart--Young--Mirsky*: the best rank-$k$ approximation is the truncated SVD
  $ A_k = sum_(i=1)^k sigma_i u_i v_i^T, quad norm(A - A_k)_2 = sigma_(k+1), quad norm(A - A_k)_F = sqrt(sum_(i > k) sigma_i^2) $

  - Storage: $k(m + n + 1)$ numbers instead of $m n$
  - PCA, compression, denoising, latent semantic analysis, recommender systems
  - Least squares and pseudo-inverse $A^+ = V Sigma^+ U^T$ (session 4)
  - Neural networks: low-rank weights, LoRA (low-rank adaptation) fine-tuning (session 9)
  #v(0.3em)
  #note[Useful only if the $sigma_i$ *decay*: many data and PDE (partial differential equation) matrices are numerically low-rank.]
]

#slide(title: [Randomized SVD])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    [
      #algo(title: [Randomized SVD])[
        + $Omega <- "randn"(n, k + p)$ #cmt[$p approx 5$--$10$]
        + $Y <- A Omega$ #cmt[GEMM / SpMM]
        + *for* $i = 1, dots.h, q$ *do* #cmt[power iterations]
          + $Y <- A (A^T Y)$ #cmt[re-orthonormalize]
        + *end*
        + $Q <- "qr"(Y)$ #cmt[$m times (k + p)$]
        + $B <- Q^T A$ #cmt[$(k + p) times n$]
        + $hat(U) Sigma V^T <- "svd"(B)$
        + $U <- Q hat(U)$; keep the first $k$ triplets
      ]
    ],
    [
      #set text(size: 17pt)
      - Finds the range of $A$ with *random* probes (Halko, Martinsson, Tropp, 2011)
      - With high probability, error close to $sigma_(k+1)$; power iterations help when $sigma_i$ decay slowly
      - Cost dominated by *matrix--matrix* products: $A$ is read $2 + 2q$ times, BLAS-3 or SpMM #sym.arrow.r fast on modern hardware
      - Few passes over the data: good for out-of-core and distributed matrices
    ],
  )
]

// ======================================================================
// Part 6 -- Graphs and the Laplacian
// ======================================================================

= Graphs and their Laplacian

#slide(title: [Graph #sym.arrow.l.r.long adjacency matrix])[
  #grid(
    columns: (auto, auto, 1fr),
    gutter: 1.0em,
    align: horizon,
    small-graph(),
    [$ A = #show-matrix(small-adjacency) $],
    [
      #set text(size: 17pt)
      - $G = (V, E)$, $n = |V|$ vertices, $|E|$ edges
      - $a_(i j) = 1$ if $\{i, j\} in E$ (weight $w_(i j)$ if weighted)
      - Undirected #sym.arrow.r $A$ symmetric; directed #sym.arrow.r not
      - Degree $d_i = sum_j a_(i j)$, $D = "diag"(d)$
      - Adjacency lists = *CSR* (session 2): `row_ptr` + `col_idx`
    ],
  )
]

#slide(title: [Matrix operations are graph operations])[
  #set text(size: 18pt)
  #grid(
    columns: (auto, 1fr),
    gutter: 1.4em,
    align: horizon,
    small-graph(vcolor: i => color.mix((mpna-orange, (100 - 18 * bfs-levels.at(i)) * 1%), (white, (18 * bfs-levels.at(i)) * 1%)),
      labels: i => str(bfs-levels.at(i))),
    [
      - $(A^k)_(i j)$ = number of walks of length $k$ from $i$ to $j$
      - *BFS* (breadth-first search) from vertex 0: next frontier = $A f$ restricted to unvisited vertices
        $ f_(k+1) = A f_k and not "visited" $
        #sym.arrow.r one SpMV over the *Boolean semiring* $(or, and)$ per level
      - Shortest paths: SpMV over $(min, +)$
      - *#sw("GraphBLAS")*: graph algorithms as sparse linear algebra over semirings
      #muted[Labels: BFS level from vertex 0. #sw("Graph 500") (session 1) measures exactly this.]
    ],
  )
]

#slide(title: [The Laplacian $L = D - A$])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.6em,
    align: horizon,
    [$ L = #show-matrix(range(8).map(i => range(8).map(j => if i == j { small-adjacency.at(i).sum() } else { -small-adjacency.at(i).at(j) })), size: 15pt) $],
    [
      #set text(size: 17pt)
      $ x^T L x = sum_({i, j} in E) (x_i - x_j)^2 >= 0 $
      - Symmetric positive *semi*-definite: $0 = lambda_1 <= lambda_2 <= dots.h <= lambda_n$
      - $L bb(1) = 0$: constant vector, eigenvalue 0
      - Multiplicity of 0 = number of *connected components*
      - $lambda_n <= 2 d_max$ (Gershgorin)
      - Normalized variant $D^(-1\/2) L D^(-1\/2)$: eigenvalues in $[0, 2]$
    ],
  )
]

#slide(title: [The Fiedler vector])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.4em,
    align: horizon,
    small-graph(vcolor: i => diverging(figdata.small.fiedler.at(i) / 0.45), labels: i => text(size: 10pt)[#calc.round(figdata.small.fiedler.at(i), digits: 2)], radius: 0.4),
    [
      #set text(size: 17pt)
      *Courant--Fischer*: $ lambda_2 = min_(x perp bb(1), norm(x) = 1) x^T L x = min sum_({i,j} in E) (x_i - x_j)^2 $
      - $lambda_2 > 0$ iff $G$ is connected: *algebraic connectivity* (Fiedler, 1973)
      - Its eigenvector, the *Fiedler vector*, assigns close values to well-connected vertices
      - Its sign (or median) splits the graph in two
      - *Cheeger*: $lambda_2 \/ 2 <= h(G) <= sqrt(2 lambda_2)$ for the normalized Laplacian ($h$: conductance of the best cut)
    ],
  )
]

#slide(title: [Spectral drawing: the eigenvectors see the shape])[
  #grid(
    columns: (auto, auto, 1fr),
    gutter: 1.6em,
    align: horizon,
    holed-figure(which: "pos"),
    holed-figure(which: "spec"),
    [
      #set text(size: 17pt)
      - Left: a grid with a hole ($n = 172$)
      - Right: vertex $i$ drawn at $(v_2 (i), v_3 (i))$, eigenvectors 2 and 3 of $L$ --- *no coordinates used*
      - The drawing minimizes $sum_({i,j} in E) norm(p_i - p_j)^2$ under orthogonality constraints (Hall, 1970)
      - Used for graph drawing and as *spectral embedding* before clustering
    ],
  )
]

// ======================================================================
// Part 7 -- Partitioning
// ======================================================================

= Graph partitioning

#slide(title: [The graph partitioning problem])[
  #set text(size: 18pt)
  Split $V$ into $k$ parts of (almost) equal size, minimizing the *edge cut* (edges between parts).
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Why]
    - *Parallel computing*: one part per process; cut edges = communication of the halo in SpMV, Krylov solvers, multigrid
    - *Sparse direct solvers*: separators give fill-reducing orderings (session 5)
    - Clustering, VLSI placement, load balancing],
    [#colhead[How hard]
    - NP-hard, even for $k = 2$
    - Heuristics are very good in practice
    - Quality: cut, balance, connectivity of parts; and *time*: partitioning must be cheaper than the computation it serves],
  )
]

#slide(title: [Spectral bisection])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.6em,
    align: horizon,
    grid-fiedler(),
    [
      #set text(size: 17pt)
      - Relaxation: minimize $x^T L x$ over $x in \{-1, +1\}^n$, $sum x_i = 0$ (hard) #sym.arrow.r over real $x perp bb(1)$ (easy: Fiedler vector)
      - Round: part 0 = vertices below the *median* of $x$ (balanced)
      - Grid $16 times 8$: Fiedler vector $= cos(pi (i + 1\/2) \/ m_x)$, the cut is the optimal one
      - $k$ parts: recursive bisection, or $k$ eigenvectors + $k$-means (*spectral clustering*, Shi--Malik 2000; Ng--Jordan--Weiss 2001)
      - Provably good cuts on planar graphs and meshes (Spielman & Teng, 2007); theory: D. Spielman, _Spectral and Algebraic Graph Theory_
    ],
  )
]

#slide(title: [Spectral bisection: the algorithm])[
  #grid(
    align: top,
    columns: (1.15fr, 1fr),
    gutter: 1.4em,
    algo(title: [Spectral bisection])[
      + $L <- D - A$
      + $sigma <- 2 d_max$ #cmt[$sigma I - L succ.eq 0$]
      + $v_0 <-$ random, minus its mean, normalized
      + Lanczos on $M = sigma I - L$, projecting out $bb(1)$ after each product #cmt[deflation]
      + $(theta, s) <-$ largest eigenpair of $T_k$
      + $x <- V_k s$, $quad lambda_2 <- sigma - theta$
      + $"part"(i) <- [x_i > "median"(x)]$
    ],
    [
      #set text(size: 17pt)
      - The *smallest* eigenvalues of $L$ become the *largest* of $sigma I - L$: Lanczos finds them first
      - $lambda_1 = 0$ (vector $bb(1)$) is removed explicitly, otherwise rounding errors bring it back
      - Cost: $k$ SpMV + orthogonalization; $k$ grows like $1 \/ sqrt(lambda_2)$
      - Exactly what you do in Lab 3
    ],
  )
]

#slide(title: [Multilevel partitioning])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.6em,
    align: horizon,
    multilevel-figure,
    [
      #set text(size: 17pt)
      - *Coarsen*: contract a matching (pairs of neighbours) repeatedly #sym.arrow.r small graph
      - *Initial partition* of the coarsest graph (any method, even spectral)
      - *Uncoarsen*: project back, *refine* the cut locally at each level (Kernighan--Lin, Fiduccia--Mattheyses)
      - Linear time, better cuts than pure spectral on most graphs
      - Tools: #sw("METIS") / #sw("ParMETIS"), #sw("Scotch") / #sw("PT-Scotch"), #sw("KaHIP"), #sw("Zoltan")
    ],
  )
]

// ======================================================================
// Part 8 -- PageRank
// ======================================================================

= PageRank

#slide(title: [PageRank])[
  #grid(
    columns: (auto, 1fr),
    gutter: 1.4em,
    align: horizon,
    pagerank-figure,
    [
      #set text(size: 17pt)
      Random surfer: follow a link with probability $alpha$, jump anywhere with probability $1 - alpha$:
      $ x = alpha P^T x + (1 - alpha) / n bb(1) $
      - $x$ = dominant eigenvector of the *Google matrix*, $lambda_1 = 1$, $|lambda_2| <= alpha$
      - Power method: error $approx alpha^k$ #sym.arrow.r about 100 iterations for $10^(-7)$ with $alpha = 0.85$
      - Each iteration = one SpMV with $P^T$ #sym.arrow.r memory-bound (session 2)
      - Dangling pages (no out-link): their mass is spread uniformly
      #muted[Node size and label: PageRank score ($alpha = 0.85$).]
    ],
  )
]

#slide(title: [PageRank: the algorithm])[
  #grid(
    align: top,
    columns: (1.15fr, 1fr),
    gutter: 1.4em,
    algo(title: [PageRank by the power method])[
      + $x <- bb(1) \/ n$
      + *repeat*
        + $z_i <- x_i \/ d_i^"out"$ #cmt[$z_i <- 0$ if dangling]
        + $delta <- sum_("dangling" i) x_i$
        + $y <- alpha A^T z + (alpha delta + 1 - alpha) \/ n$ #cmt[SpMV]
        + $r <- norm(y - x)_1$, $quad x <- y$
      + *until* $r <= "tol"$
    ],
    [
      #set text(size: 17pt)
      - $sum_i x_i = 1$ is preserved: no normalization needed
      - $A^T z$ from the CSR of $A$ = a *scatter* ($y_j mono(+=) z_i$): store $A^T$ (CSC) for a parallel gather
      - Real web graphs: billions of vertices, distributed SpMV, graph partitioning to reduce communication
      - Personalized PageRank: jump to a chosen set of vertices instead of $bb(1) \/ n$
    ],
  )
]

// ======================================================================
// Take-home
// ======================================================================

#slide(title: [Take-home messages])[
  #set text(size: 17pt)
  - All eigensolvers are iterative; symmetric problems are the well-behaved ones
  - A few eigenpairs of a large sparse matrix: *Krylov* methods, built on SpMV
    - Lanczos: three-term recurrence, convergence driven by $sqrt("gap")$, but loses orthogonality
    - Restarted variants in #sw("ARPACK") / #sw("SLEPc")\; shift-and-invert for interior eigenvalues
  - All eigenpairs of a dense matrix: reduction + QR algorithm (#sw("LAPACK")), $O(n^3)$
  - SVD: the most useful decomposition; never form $A^T A$; randomized SVD = GEMM-rich and fast
  - Graphs and sparse matrices are the same data structure (CSR = adjacency lists)
  - $L = D - A$ is positive semi-definite; the Fiedler vector gives spectral bisection, clustering and drawing; multilevel partitioners in practice
  - PageRank and BFS are SpMV in disguise: memory-bound, like everything sparse
]

// ======================================================================
// Lab & next session
// ======================================================================

= Lab 3

#slide(title: [Lab 3 --- Eigenvalues, SVD and graphs])[
  #set text(size: 17pt)
  #grid(
    align: top,
    columns: (1.2fr, 1fr),
    gutter: 1.6em,
    [
      1. Power iteration on 2D Poisson; iterations vs $m$, compare with $lambda_2 \/ lambda_1$
      2. Lanczos on your CSR SpMV; loss of orthogonality, ghost eigenvalues, re-orthogonalization
      3. Graph Laplacian in CSR; Fiedler vector by deflated Lanczos; spectral bisection of grids
      4. Randomized SVD in #sw("NumPy"): error vs $sigma_(k+1)$, oversampling, power iterations
      5. _(optional)_ #sw("METIS") on real graphs; PageRank on a web graph
    ],
    [
      ```sh
      cd session3/lab/eigen
      make        # uses your Lab 2 code
      ./eigen poisson2d:30 power
      ./eigen poisson2d:30 \
          lanczos 300 none > none.csv
      cd ../graph && make
      ./graph grid:60x30 fiedler
      python3 ../eigen/rsvd.py
      ```
    ],
  )
]

#slide(title: [Next session & before it])[
  #colhead[Next session: dense factorizations]
  - Triangular systems, LU with partial pivoting, Cholesky; stability and conditioning
  - Blocked algorithms on top of GEMM (session 1), #sw("LAPACK")\; mixed precision
  - QR: Gram--Schmidt, Householder, Givens; least squares
  - Parallel dense: tiles and tasks, tall-skinny QR, #sw("HPL")

  #v(0.6em)
  #colhead[Before next session]
  - Finish Lab 3 parts 1--4; send the report and plots
  - Re-read the GEMM lab: blocked LU and QR rely on it

  #v(1fr)
  #align(center)[#text(size: 26pt)[*Questions?*]]
  #v(1fr)
]



#software-slide()

// ======================================================================
// Appendix -- acronyms
// ======================================================================

#slide(title: [Acronyms (1/4) --- eigenvalues: methods and concepts])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [COO], [coordinate (sparse format)],
      [CSR], [compressed sparse row],
      [SpMV], [sparse matrix--vector product],
      [SpMM], [sparse matrix #sym.times dense matrix (block of vectors)],
      [NUMA], [non-uniform memory access],
      [SVD], [singular value decomposition],
      [QR], [factorization $A = Q R$, $Q$ orthogonal, $R$ upper triangular],
      [PCA], [principal component analysis],
      [PDE], [partial differential equation],
    ),
    acronym-table(
      [CG], [conjugate gradient],
      [GMRES], [generalized minimal residual],
      [LOBPCG], [locally optimal block preconditioned conjugate gradient],
      [MRRR], [multiple relatively robust representations],
      [BLAS], [Basic Linear Algebra Subprograms (level 1: vector, 2: matrix--vector, 3: matrix--matrix)],
      [GEMM], [general matrix--matrix multiply],
      [GEMV], [general matrix--vector multiply],
      [LoRA], [low-rank adaptation (of neural networks)],
    ),
  )
]

#slide(title: [Acronyms (2/4) --- eigensolvers: software and hardware])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [#sw("LAPACK")], [Linear Algebra PACKage],
      [#sw("ScaLAPACK")], [Scalable #sw("LAPACK") (distributed memory)],
      [#sw("ELPA")], [Eigenvalue soLvers for Petaflop Applications],
      [#sw("MAGMA")], [Matrix Algebra on GPU and Multicore Architectures],
      [#sw("PLASMA")], [Parallel Linear Algebra Software for Multicore Architectures],
      [#sw("ARPACK")], [ARnoldi PACKage (ARPACK-ng: next generation)],
    ),
    acronym-table(
      [#sw("SLEPc")], [Scalable Library for Eigenvalue Problem computations],
      [#sw("PETSc")], [Portable, Extensible Toolkit for Scientific computation],
      [#sw("PRIMME")], [PReconditioned Iterative MultiMethod Eigensolver],
      [#sw("cuSOLVER")], [NVIDIA dense and sparse solvers for #sw("CUDA")],
      [MPI], [Message Passing Interface],
      [GPU], [graphics processing unit],
    ),
  )
  #v(0.3em)
  #text(size: 15pt)[*#sw("LAPACK") names*: `d` double precision #sym.dot.c `sy` symmetric, `ge` general #sym.dot.c `ev` eigenvalues, `evd` divide & conquer, `evr` MRRR #sym.dot.c `gesvd` / `gesdd` SVD by QR iteration / divide & conquer.]
]

#slide(title: [Acronyms (3/4) --- graphs: methods and concepts])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [BFS], [breadth-first search],
      [CSR, CSC], [compressed sparse row / column],
      [SpMV], [sparse matrix--vector product],
      [PDE], [partial differential equation],
      [VLSI], [very-large-scale integration (chip design)],
      [KL, FM], [Kernighan--Lin, Fiduccia--Mattheyses (local refinement of a cut)],
    ),
    acronym-table(
      [$L$, $D$, $A$, $B$], [Laplacian, degree, adjacency, incidence matrices],
      [$lambda_2$], [algebraic connectivity (second smallest eigenvalue of $L$)],
      [$h(G)$], [conductance / Cheeger constant of the graph],
      [$alpha$], [PageRank damping factor (probability to follow a link)],
    ),
  )
]

#slide(title: [Acronyms (4/4) --- graphs: software and data])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [#sw("METIS"), #sw("ParMETIS")], [graph partitioning and ordering library (Karypis, Kumar) and its MPI version],
      [#sw("Scotch"), #sw("PT-Scotch")], [graph partitioning and ordering library (Inria, LaBRI) and its MPI version],
      [#sw("KaHIP")], [Karlsruhe High Quality Partitioning],
      [#sw("Zoltan")], [load-balancing toolkit (Sandia, #sw("Trilinos"))],
    ),
    acronym-table(
      [#sw("GraphBLAS")], [standard API for graph algorithms in the language of linear algebra],
      [#sw("DIMACS10")], [10th DIMACS implementation challenge (graph partitioning): benchmark graphs],
      [DIMACS], [Center for Discrete Mathematics and Theoretical Computer Science],
      [#sw("SNAP")], [Stanford Network Analysis Project (network datasets)],
      [MPI], [Message Passing Interface],
    ),
  )
]
