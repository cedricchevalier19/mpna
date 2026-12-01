// session2.typ
// MPNA: Méthodes et Programmation Numériques Avancées 
// M2 CHPS (UVSQ) and M2 Modélisation et simulation avec le calcul haute performance (Université Paris-Saclay)
// Session 2: Sparse data structures
//
// Compile from the project root:  make   (or: typst compile --root . session2/session2.typ)

#import "../common/mpna.typ": *

#show: mpna-slides.with(
  session: 2,
  subtitle: [Sparse data structures],
  date: "2 December 2026",
  topics: [Where sparsity comes from #sym.dot.c COO, CSR, CSC, ELL, SELL, BSR #sym.dot.c SpMV performance],
)

// ----------------------------------------------------------------------
// Figures
// ----------------------------------------------------------------------

// Sparsity pattern ("spy plot") of the 2D 5-point Laplacian on an m x m grid.
#let spy-poisson2d(m, size: 7cm) = {
  let n = m * m
  let h = size / n
  box(width: size, height: size, stroke: 0.6pt + luma(120), {
    for p in range(n) {
      let i = calc.div-euclid(p, m)
      let j = calc.rem(p, m)
      let cols = (p,)
      if i > 0 { cols.push(p - m) }
      if i < m - 1 { cols.push(p + m) }
      if j > 0 { cols.push(p - 1) }
      if j < m - 1 { cols.push(p + 1) }
      for q in cols {
        place(dx: q * h, dy: p * h, rect(
          width: h,
          height: h,
          fill: if q == p { mpna-orange } else { mpna-dark },
          stroke: none,
        ))
      }
    }
  })
}

// 5-point stencil on a small grid
#let stencil-figure = cetz.canvas(length: 0.9cm, {
  import cetz.draw: *
  for i in range(5) {
    line((0, i), (4, i), stroke: luma(180))
    line((i, 0), (i, 4), stroke: luma(180))
  }
  line((1, 2), (3, 2), stroke: 2pt + mpna-dark)
  line((2, 1), (2, 3), stroke: 2pt + mpna-dark)
  for (x, y) in ((1, 2), (3, 2), (2, 1), (2, 3)) {
    circle((x, y), radius: 0.17, fill: mpna-dark, stroke: none)
    content((x + 0.35, y + 0.3), text(size: 13pt)[$-1$])
  }
  circle((2, 2), radius: 0.2, fill: mpna-orange, stroke: none)
  content((2.35, 2.32), text(size: 13pt)[$4$])
})

// The small example matrix used for every format
#let example-matrix = $A = mat(
  10, 0, 0, 2;
  3, 9, 0, 0;
  0, 7, 8, 7;
  0, 0, 0, 5;
)$

#let arr(name, ..items) = {
  set text(size: 16pt)
  grid(
    columns: (5em,) + (2.1em,) * items.pos().len(),
    rows: 1.3em,
    align: center + horizon,
    stroke: (x, y) => if x > 0 { 0.6pt + luma(140) },
    fill: (x, y) => if x > 0 { luma(246) },
    align(left, raw(name)), ..items.pos().map(v => [#v]),
  )
}

// Padding entries in ELLPACK / SELL arrays
#let pad(body) = text(fill: mpna-orange, weight: "bold", body)

// Row lengths of the 16-row matrix used in the ELLPACK / SELL figures (nnz = 61)
#let fig-lens = (3, 7, 2, 4, 3, 8, 1, 4, 2, 6, 3, 3, 7, 2, 1, 5)

// Rows packed to the left (dark = non-zero, orange = padding), sorted by decreasing
// length inside windows of sigma rows, then cut into slices of C rows, each padded
// to its own width. C = n gives ELLPACK. The number of stored slots is computed.
#let sell-figure(lens, C: none, sigma: 1, cell: 0.3cm, title: none) = {
  let n = lens.len()
  let C = if C == none { n } else { C }
  let order = range(0, n, step: sigma)
    .map(s => range(s, calc.min(s + sigma, n)).sorted(key: i => -lens.at(i)))
    .flatten()
  let rows = ()
  let stored = 0
  for s in range(0, n, step: C) {
    let sl = order.slice(s, calc.min(s + C, n))
    let w = calc.max(..sl.map(i => lens.at(i)))
    stored += w * sl.len()
    if s > 0 { rows.push(v(4pt)) }
    for i in sl {
      rows.push(stack(
        dir: ltr,
        spacing: 1.5pt,
        box(width: 1.3em, height: cell, align(right + horizon, text(size: 9pt, fill: luma(110))[#i])),
        h(2pt),
        ..range(w).map(j => if j < lens.at(i) {
          box(width: cell, height: cell, fill: mpna-dark)
        } else {
          box(width: cell, height: cell, stroke: 0.8pt + mpna-orange)
        }),
      ))
    }
  }
  let nnz = lens.sum()
  stack(
    spacing: 1.5pt,
    text(size: 14pt, weight: "bold", title),
    v(4pt),
    ..rows,
    v(6pt),
    text(size: 13pt)[#stored slots (#calc.round(stored / nnz, digits: 2) #sym.times nnz)],
  )
}

// CSR of the running example with its two indirections drawn as arrows:
// row_ptr[i] -> first entry of row i in col_idx / val, and the row's segment
// (one colour per row, same colour in the matrix next to it).
#let csr-colours = (rgb("#3b6ea8"), rgb("#4f8a3a"), mpna-orange, rgb("#8a4fa8"))
#let csr-matrix = {
  let c(i, v) = text(fill: csr-colours.at(i), weight: "bold")[#v]
  let z = text(fill: luma(170))[0]
  $A = mat(
    #c(0, 10), #z, #z, #c(0, 2) ;
    #c(1, 3), #c(1, 9), #z, #z ;
    #z, #c(2, 7), #c(2, 8), #c(2, 7) ;
    #z, #z, #z, #c(3, 5) ;
  )$
}
#let csr-figure = cetz.canvas(length: 0.95cm, {
  import cetz.draw: *
  let rp = (0, 2, 4, 7, 8)
  let ci = (0, 3, 0, 1, 1, 2, 3, 3)
  let vv = (10, 2, 3, 9, 7, 8, 7, 5)
  let row-of(k) = range(4).find(i => rp.at(i) <= k and k < rp.at(i + 1))
  let h = 0.8
  let cell(x, y, body, colour: none) = {
    rect((x, y), (x + 1, y + h),
      fill: if colour == none { white } else { colour.lighten(80%) },
      stroke: 0.6pt + luma(140))
    content((x + 0.5, y + h / 2), text(size: 15pt, body))
  }
  let label(y, name) = content((-0.25, y + h / 2), anchor: "east", text(size: 14pt, raw(name)))
  // row_ptr, with the row number above each cell
  let yr = 3.2
  label(yr, "row_ptr")
  for i in range(5) {
    cell(i, yr, [#rp.at(i)], colour: if i < 4 { csr-colours.at(i) })
    content((i + 0.5, yr + h + 0.3), text(size: 11pt, fill: luma(110))[#i])
  }
  // col_idx and val, coloured by row, with the index k below
  let yc = 0.8
  let yv = yc - h
  label(yc, "col_idx")
  label(yv, "val")
  for k in range(8) {
    let col = csr-colours.at(row-of(k))
    cell(k, yc, [#ci.at(k)], colour: col)
    cell(k, yv, [#vv.at(k)], colour: col)
    content((k + 0.5, yv - 0.3), text(size: 11pt, fill: luma(110))[#k])
  }
  content((-0.25, yv - 0.3), anchor: "east", text(size: 11pt, fill: luma(110))[$k$])
  // arrows: row_ptr[i] points to the first entry of row i (row_ptr[4] = nnz: the end)
  for i in range(5) {
    let col = if i < 4 { csr-colours.at(i) } else { luma(110) }
    line((i + 0.5, yr), (rp.at(i), yc + h + 0.05),
      stroke: 1.4pt + col, mark: (end: ">", fill: col))
  }
  // one brace per row under the k indices
  for i in range(4) {
    let (a, b) = (rp.at(i), rp.at(i + 1))
    line((a + 0.08, yv - 0.65), (b - 0.08, yv - 0.65), stroke: 1.6pt + csr-colours.at(i))
    content(((a + b) / 2, yv - 1.0), text(size: 12pt, fill: csr-colours.at(i))[row #i])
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
    [#colhead[Session 1: dense GEMM]
    - Performance is set by *data movement*: arithmetic intensity, roofline
    - GEMM reaches #sym.approx 80--90 % of peak thanks to blocking, packing, register reuse
    - #sw("HPL") (High-Performance Linpack) #sym.approx GEMM (general matrix--matrix multiply); #sw("HPCG") (High-Performance Conjugate Gradient) #sym.approx 1 % of #sw("HPL")],
    [#colhead[Today: sparse matrices]
    - Where sparse matrices come from
    - How to store them: COO, CSR, CSC, ELL, SELL-$C$-$sigma$, BSR
    - SpMV (sparse matrix--vector product), the kernel behind #sw("HPCG") and every iterative solver: how fast can it go?],
  )
  #v(0.6em)
  #note[Lab 2 builds the sparse code base reused in sessions 3 to 8.]
]

// ======================================================================
// Part 1 -- Where sparsity comes from
// ======================================================================
= Where sparse matrices come from

#slide(title: [What is a sparse matrix?])[
  #set text(size: 18pt)
  #quote(block: true, attribution: [attributed to J. H. Wilkinson])[A matrix is sparse when it has enough zeros that it pays to take advantage of them.]

  #v(0.4em)
  - Typical: a few to a few hundred non-zeros per row, *independent of $n$*: $"nnz" = O(n)$
  - Storing only the non-zeros: memory $O("nnz")$ instead of $O(n^2)$, SpMV in $O("nnz")$ flops instead of $O(n^2)$
  #v(0.3em)
  #data-table(
    columns: 3,
    align: (left, right, right),
    [$n = 10^6$, 5 non-zeros per row], [Dense], [Sparse (CSR)],
    [Memory], [$8 dot 10^12$ B = 8 TB], [#sym.approx 64 MB],
    [$y = A x$], [$2 dot 10^12$ flops], [$10^7$ flops],
  )
]

#slide(title: [Finite differences: the Poisson problem])[
  #grid(
    columns: (auto, auto, 1fr),
    gutter: 1.4em,
    align: horizon,
    stencil-figure,
    spy-poisson2d(4, size: 6.5cm),
    [
      #set text(size: 17pt)
      $-Delta u = f$ on a square, $m times m$ grid, $h = 1\/(m+1)$:
      $ 4 u_(i,j) - u_(i-1,j) - u_(i+1,j) \ - u_(i,j-1) - u_(i,j+1) = h^2 f_(i,j) $
      - Numbering $p = i m + j$ #sym.arrow.r $n = m^2$ unknowns
      - #sym.lt.eq 5 non-zeros per row: $"nnz" = 5m^2 - 4m$
      - 5 diagonals, at offsets $0, plus.minus 1, plus.minus m$
      - 3D: 7-point stencil, offsets $plus.minus 1, plus.minus m, plus.minus m^2$
      #muted[Spy plot: $m = 4$, $n = 16$.]
    ],
  )
]

#slide(title: [Finite elements and graphs])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Finite elements]
    - Unstructured mesh, $a_(i j) eq.not 0$ when basis functions $i$ and $j$ share an element
    - Assembled element by element: the same $(i, j)$ receives several contributions #sym.arrow.r *duplicates to sum*
    - Several unknowns per node (velocity, displacement...) #sym.arrow.r small dense *blocks*
    - Irregular, but bounded row lengths],
    [#colhead[Graphs and networks]
    - Adjacency matrix: $a_(i j) = 1$ if edge $(i, j)$
    - Web, social networks, road networks, circuits
    - Power-law degree distribution: a few rows with millions of entries, most with one or two
    - No locality: neighbours are anywhere in memory],
  )
  #v(0.5em)
  #note[Matrix $<->$ graph: rows/columns are vertices, non-zeros are edges. We use it again in sessions 3 and 5.]
]

// ======================================================================
// Part 2 -- Formats
// ======================================================================
= Storage formats

#slide(title: [Running example])[
  #set text(size: 18pt)
  #grid(
    columns: (auto, 1fr),
    gutter: 2.5em,
    align: horizon,
    text(size: 22pt, example-matrix),
    [
      - $n = 4$, $"nnz" = 8$
      - Every format stores the *values* (8 doubles) plus some *index* information
      - What changes: how indices are stored, in which order, and with what padding
      - Criteria: memory, ease of construction, speed of SpMV, parallelism, SIMD (single instruction, multiple data)
    ],
  )
]

#slide(title: [COO --- coordinate format])[
  #grid(
    columns: (auto, 1fr),
    gutter: 2em,
    align: horizon,
    text(size: 18pt, example-matrix),
    [
      #arr("row", 0, 0, 1, 1, 2, 2, 2, 3)
      #v(-0.4em)
      #arr("col", 0, 3, 0, 1, 1, 2, 3, 3)
      #v(-0.4em)
      #arr("val", 10, 2, 3, 9, 7, 8, 7, 5)
    ],
  )
  #v(0.4em)
  #set text(size: 17pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Pros]
    - Simplest; entries in *any order*, duplicates allowed
    - Ideal for *assembly* and for file formats (#sw("Matrix Market"))],
    [#colhead[Cons]
    - $8 + 4 + 4 = 16$ bytes per non-zero
    - SpMV: scattered writes to $y$ #sym.arrow.r races in parallel
    - No direct access to a row],
  )
]

#slide(title: [CSR --- compressed sparse row])[
  #grid(
    columns: (auto, 1fr),
    gutter: 2.5em,
    align: horizon,
    text(size: 18pt, csr-matrix),
    csr-figure,
  )
  #v(0.2em)
  #set text(size: 17pt)
  - Two indirections: `row_ptr[i]` #sym.arrow.r where row $i$ starts in `col_idx` / `val`; `col_idx[k]` #sym.arrow.r the column of `val[k]`
  - Row 2: $k = $ `row_ptr[2]` $= 4$ to `row_ptr[3]` $- 1 = 6$ #sym.arrow.r $(1, 7), (2, 8), (3, 7)$, i.e. $a_(21) = 7$, $a_(22) = 8$, $a_(23) = 7$
  - Memory: $12 "nnz" + 4(n + 1)$ bytes (32-bit indices) --- the *de facto* standard (#sw("SciPy") `csr_array`, #sw("PETSc") AIJ, #sw("MKL"), #sw("cuSPARSE")...); fast row access, expensive insertion
  #muted[`row_ptr[n]` = nnz closes the last row. 64-bit indices when nnz #sym.gt.eq $2^31$: 16 bytes per non-zero.]
]

#slide(title: [CSC --- compressed sparse column])[
  #grid(
    columns: (auto, 1fr),
    gutter: 2em,
    align: horizon,
    text(size: 18pt, example-matrix),
    [
      #arr("col_ptr", 0, 2, 4, 5, 8)
      #v(-0.4em)
      #arr("row_idx", 0, 1, 1, 2, 2, 0, 2, 3)
      #v(-0.4em)
      #arr("val", 10, 3, 9, 7, 8, 2, 7, 5)
    ],
  )
  #v(0.4em)
  #set text(size: 17pt)
  - CSR of $A^T$: same memory, column access
  - Used by sparse direct solvers (column elimination, session 5): #sw("SuiteSparse"), #sw("SuperLU"), MATLAB
  - SpMV $y = A x$ in CSC = scatter $y mono(+=) x_j a_(:, j)$ #sym.arrow.r write conflicts in parallel
  - Conversely, CSR gives $y = A^T x$ as a scatter: keep both if you need both products
]

#slide(title: [COO #sym.arrow.r CSR in $O("nnz" + n)$])[
  #grid(
    align: top,
    columns: (1.15fr, 1fr),
    gutter: 1.2em,
    [
      ```c
      // rp: row_ptr, ci: col_idx, v: values
      // 1. histogram of row lengths
      for (k = 0; k < nnz; k++) rp[row[k]+1]++;
      // 2. exclusive prefix sum
      for (i = 0; i < n; i++) rp[i+1] += rp[i];
      // 3. scatter (counting sort)
      memcpy(next, rp, n * sizeof(int));
      for (k = 0; k < nnz; k++) {
        int p = next[row[k]]++;
        ci[p] = col[k];  v[p] = val[k];
      }
      // 4. per row: sort columns, sum duplicates
      ```
    ],
    [
      #set text(size: 17pt)
      - No global sort: a *counting sort* on rows
      - Step 4 works on short rows (insertion sort is fine)
      - Summing duplicates = finite-element assembly
      - The prefix sum is also the key step of a parallel construction
      #v(0.4em)
      #muted[Same algorithm as transposing a CSR matrix.]
    ],
  )
]

#slide(title: [ELLPACK --- step 1: pack every row to the left])[
  #set text(size: 17pt)
  #grid(
    columns: (auto, auto, 1fr),
    gutter: 1.6em,
    align: horizon,
    text(size: 17pt, example-matrix),
    text(size: 16pt)[
      `col_idx` ($n times w$)
      $ mat(0, 3, #pad[-1] ; 0, 1, #pad[-1] ; 1, 2, 3; 3, #pad[-1], #pad[-1]) $
      `val` ($n times w$)
      $ mat(10, 2, #pad[0] ; 3, 9, #pad[0] ; 7, 8, 7; 5, #pad[0], #pad[0]) $
    ],
    [
      - Slide the non-zeros of each row to the left, keep their column index
      - The result has $w$ columns, $w$ = *longest row* (here $w = 3$, row 2)
      - Shorter rows are filled with #pad[padding]: column $-1$, value $0$ (contributes $0$ to $y$)
      - Row $i$ always starts at slot $0$ #sym.arrow.r no `row_ptr`
    ],
  )
  #v(0.3em)
  #note[CSR: rows of *different* lengths, one after the other. ELLPACK: a *rectangle* $n times w$, every row has the same length.]
]

#slide(title: [ELLPACK --- step 2: store the rectangle column by column])[
  #set text(size: 17pt)
  Entry $j$ of row $i$ is at index $k = j n + i$ ($n = 4$):
  #v(0.2em)
  #arr("j", ..((0,) * 4 + (1,) * 4 + (2,) * 4).map(j => muted[#j]))
  #v(-0.4em)
  #arr("col_idx", 0, 0, 1, 3, 3, 1, 2, pad[-1], pad[-1], pad[-1], 3, pad[-1])
  #v(-0.4em)
  #arr("val", 10, 3, 7, 5, 2, 9, 8, pad[0], pad[0], pad[0], 7, pad[0])
  #v(0.3em)
  #grid(
    align: top,
    columns: (1.1fr, 1fr),
    gutter: 1.4em,
    [
      ```c
      // ci = col_idx, w = width
      for (int j = 0; j < w; j++)
        for (int i = 0; i < n; i++) { // SIMD
          int k = j*n + i;  // contiguous in i
          if (ci[k] >= 0)
            y[i] += val[k] * x[ci[k]];
        }
      ```
    ],
    [
      - Lane / GPU thread $i$ handles row $i$
      - At step $j$, rows $i, i+1, ...$ read *consecutive* addresses: one vector load, one coalesced GPU transaction
      - Row-major ($k = i w + j$) would put lanes $w$ entries apart
      - All rows run the same $w$ steps: no short, irregular inner loop as in CSR
    ],
  )
]

#slide(title: [ELLPACK --- the price of padding])[
  #set text(size: 17pt)
  #grid(
    columns: (auto, 1fr),
    gutter: 2em,
    align: horizon,
    sell-figure(fig-lens, title: [ELL, $w = 8$]),
    [
      - Stored and *read at every SpMV*: $w n$ slots, $12 w n$ bytes
      - Overhead $= w n \/ "nnz"$ = longest row #sym.div average row
      #data-table(
        size: 15pt,
        columns: 3,
        align: (left, center, right),
        [Matrix], [avg / max row], [$w n \/ "nnz"$],
        [2D Poisson], [#sym.approx 5 / 5], [#sym.approx 1.0],
        [FEM mesh], [#sym.approx 15 / 30], [#sym.approx 2],
        [Example on the left], [3.8 / 8], [2.1],
        [Power-law graph, $n = 10^6$], [10 / $10^6$], [$10^5$ (12 TB!)],
      )
      - SpMV is memory-bound: $2 times$ the bytes #sym.arrow.r $2 times$ the time
      #muted[Padding is paid globally because of the single longest row.]
    ],
  )
]

#slide(title: [SELL-$C$ --- pad slice by slice])[
  #set text(size: 17pt)
  #grid(
    columns: (auto, 1fr),
    gutter: 2em,
    align: horizon,
    text(size: 17pt, example-matrix),
    [
      - Cut the rows into *slices* of $C$ consecutive rows ($C$ = SIMD width: 8 doubles in AVX-512; GPU warp: 32)
      - Each slice is an ELLPACK of $C$ rows, padded to *its own* width $w_s$, stored column by column
      - `slice_ptr[s]`: start of slice $s$; entry $j$ of row $r$ of slice $s$ at `slice_ptr[s]` $+ j C + r$
    ],
  )
  #v(0.2em)
  Example, $C = 2$: slice 0 = rows 0--1 ($w_0 = 2$), slice 1 = rows 2--3 ($w_1 = 3$)
  #v(0.1em)
  #arr("slice_ptr", 0, 4, 10)
  #v(-0.4em)
  #arr("col_idx", 0, 0, 3, 1, 1, 3, 2, pad[3], 3, pad[3])
  #v(-0.4em)
  #arr("val", 10, 3, 2, 9, 7, 5, 8, pad[0], 7, pad[0])
  #v(0.2em)
  #muted[10 slots instead of 12 for ELL (8 non-zeros).]
  #note[SpMV only *sums* products: a padding entry with value $0$ and any valid column (here the row's last one) adds $0 times x_j = 0$. No test in the loop, unlike column $-1$.]
]

#slide(title: [SELL-$C$-$sigma$ --- sort rows to fill the slices])[
  #set text(size: 16pt)
  #grid(
    columns: (auto, auto, auto, 1fr),
    gutter: 1.3em,
    align: top,
    sell-figure(fig-lens, C: 4, title: [$C = 4$, $sigma = 1$]),
    sell-figure(fig-lens, C: 4, sigma: 8, title: [$C = 4$, $sigma = 8$]),
    sell-figure(fig-lens, C: 4, sigma: 16, title: [$C = 4$, $sigma = 16$]),
    [
      - Long and short rows mixed in a slice #sym.arrow.r padding remains
      - Sort the rows by *decreasing length* inside windows of $sigma$ rows, then slice
      - Larger $sigma$: less padding, but rows move further #sym.arrow.r worse cache reuse of $x$ and $y$
      - $y$ comes out *permuted*: keep `perm`, or use $P A P^T$ throughout the solver
      - $C = 1$: CSR #sym.dot.c $C = n$, $sigma = 1$: ELLPACK
    ],
  )
  #muted[Dark: non-zero, #pad[orange]: padding; numbers are the original row indices. ELL needs 128 slots for these 61 non-zeros.]
]

#slide(title: [SELL-$C$-$sigma$ SpMV])[
  #grid(
    align: top,
    columns: (1.15fr, 1fr),
    gutter: 1.4em,
    [
      ```c
      // sp = slice_ptr, ci = col_idx
      #pragma omp parallel for schedule(dynamic)
      for (int s = 0; s < nslices; s++) {
        double t[C] = {0};  // C: compile-time
        int w = (sp[s+1] - sp[s]) / C;
        for (int j = 0; j < w; j++)
          for (int r = 0; r < C; r++) {  // SIMD
            int k = sp[s] + j*C + r;
            t[r] += val[k] * x[ci[k]];
          }
        for (int r = 0; r < C; r++)
          y[perm[s*C + r]] = t[r];
      }
      ```
    ],
    [
      #set text(size: 17pt)
      - Inner loop over $r$ = *one vector instruction* ($x$ read with a gather)
      - $t$ stays in registers; $y$ written once per row
      - Slices are independent: OpenMP over slices, or one warp per slice on a GPU
      - Memory: $12 ("nnz" + "padding") + 4 n \/ C$ bytes, padding usually a few %
      #v(0.3em)
      #note[One format for CPUs with wide SIMD and for GPUs. Kreutzer, Hager, Wellein, Fehske, Bishop, _SIAM J. Sci. Comput._ 36(5), 2014.]
    ],
  )
]

#slide(title: [Block formats and others])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[BSR --- block CSR]
    - CSR of dense $b times b$ blocks ($b$ = unknowns per mesh node, e.g. 3 in 3D elasticity)
    - One column index per *block*: $8 + 4\/b^2$ bytes per non-zero
    - Dense block #sym.times vector #sym.arrow.r register reuse, SIMD
    - #sw("PETSc") BAIJ, #sw("MKL") BSR, #sw("cuSPARSE") BSR],
    [#colhead[Other formats]
    - DIA (diagonal format): store diagonals (structured stencils only)
    - Hybrid ELL + COO for the few long rows
    - Hierarchical / compressed indices (delta encoding)
    - *Matrix-free*: do not store $A$ at all, apply the stencil #sym.arrow.r $I$ much higher],
  )
]

#slide(title: [Summary of formats])[
  #set text(size: 17pt)
  #align(center, data-table(
    columns: 5,
    align: (left, right, left, left, left),
    [Format], [Bytes / nnz], [Construction], [SpMV], [Used for],
    [COO], [16], [trivial, any order], [scatter, races], [assembly, files],
    [CSR], [12 (+ $4 n$)], [from COO, $O("nnz")$], [rows in parallel], [default, CPUs],
    [CSC], [12 (+ $4 n$)], [from COO, $O("nnz")$], [scatter], [direct solvers],
    [ELL], [$12 w n \/ "nnz"$], [needs max length], [SIMD, coalesced], [GPUs, regular],
    [SELL-$C$-$sigma$], [#sym.approx 12], [sort + slices], [SIMD, coalesced], [CPUs & GPUs],
    [BSR], [$8 + 4\/b^2$], [needs blocks], [register reuse], [multi-dof PDEs],
  ))
]

#slide(title: [Files and libraries])[
  #set text(size: 18pt)
  #grid(
    align: top,
    columns: (1.25fr, 1fr),
    gutter: 1.6em,
    [
      #colhead[#sw("Matrix Market") (`.mtx`)]
      #show raw.where(block: true): set text(size: 12pt)
      ```text
      %%MatrixMarket matrix coordinate real general
      % comments
      4 4 8
      1 1 10.0
      1 4 2.0
      2 1 3.0
      ...
      ```
      #text(size: 16pt)[1-based COO; `symmetric` stores only one triangle.]
    ],
    [
      #colhead[Where to find matrices]
      - #sw("SuiteSparse") Matrix Collection (`sparse.tamu.edu`): matrices from real applications, FEM, circuits, graphs...

      #colhead[Libraries]
      - #sw("SciPy") `scipy.sparse` (prototyping)
      - #sw("PETSc"), #sw("Trilinos"), #sw("Eigen"), #sw("Intel MKL"), #sw("cuSPARSE") / #sw("rocSPARSE")
    ],
  )
]

// ======================================================================
// Part 3 -- SpMV
// ======================================================================
= SpMV: sparse matrix--vector product

#slide(title: [CSR SpMV])[
  #grid(
    align: top,
    columns: (1.1fr, 1fr),
    gutter: 1.4em,
    [
      ```c
      // rp = row_ptr, ci = col_idx
      for (int i = 0; i < n; i++) {
        double s = 0.0;
        for (int k = rp[i]; k < rp[i+1]; k++)
          s += val[k] * x[ci[k]];
        y[i] = s;
      }
      ```
      #set text(size: 17pt)
      - `val`, `col_idx`: streamed once, contiguous
      - `x[ci[k]]`: *indirect*, irregular access
      - Short inner loops: overhead, poor vectorization
    ],
    [
      #set text(size: 17pt)
      #colhead[Minimum traffic per SpMV]
      #data-table(
        size: 16pt,
        columns: 2,
        align: (left, right),
        [Array], [Bytes],
        [`val`], [$8 "nnz"$],
        [`col_idx`], [$4 "nnz"$],
        [`row_ptr`], [$4 (n + 1)$],
        [$x$ (each once)], [$8 n$],
        [$y$ (write)], [$8 n$],
      )
      Flops: $2 "nnz"$
    ],
  )
]

#slide(title: [How fast can SpMV go?])[
  #set text(size: 18pt)
  $ I = (2 "nnz") / (12 "nnz" + 20 n) < 1/6 "flop/byte" $

  #v(0.3em)
  - 2D Poisson ($"nnz" approx 5n$): $I approx 10 \/ 80 = 1\/8$ #sym.dot.c 3D Poisson ($approx 7 n$): $I approx 14 \/ 104 approx 0.13$
  - Bound: $P <= I times B$: with $B = 300$ GB/s #sym.arrow.r at most #sym.approx 40--50 GFlop/s, *whatever the core count*
  - The matrix values and indices alone ($12$ bytes per non-zero) dominate the traffic
  #v(0.4em)
  #note[SpMV is memory-bound on every modern machine: the goal is to reach the *#sw("STREAM") bandwidth*, not the flop/s peak. Measure performance in GB/s.]
]

#slide(title: [The access to $x$])[
  #set text(size: 18pt)
  The model assumes each $x_j$ is loaded *once*. True only if $x$ stays in cache between uses:

  - Poisson with natural ordering: row $i$ uses $x_(i-m) dots.h x_(i+m)$ #sym.arrow.r a window of $2m$ doubles must fit in cache
  - Random numbering: every $x_j$ access is a cache miss #sym.arrow.r 64 bytes for 8 useful
  - Graphs: hubs are reused, but most accesses are random

  #v(0.4em)
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.6em,
    [#colhead[Remedy: reorder]
    - Reverse Cuthill--McKee: reduce the *bandwidth* $max |i - j|$
    - Graph partitioning, space-filling curves (session 3)],
    [#colhead[Same matrix, different speed]
    - $P A P^T$ has the same spectrum, same solution (permuted)
    - ... but SpMV can be several times faster],
  )
]

#slide(title: [Reducing the traffic])[
  #set text(size: 18pt)
  Since bytes are the cost, remove bytes:

  - *Symmetric storage*: keep only one triangle #sym.arrow.r #sym.approx half the matrix traffic (but scattered updates of $y$)
  - *Smaller indices*: 32-bit instead of 64-bit; 16-bit deltas inside a block
  - *Lower precision* values: `float` matrix with `double` vectors --- 8 instead of 12 bytes per non-zero
  - *Several vectors at once* (SpMM: sparse #sym.times dense matrix, $Y = A X$ with $k$ columns): matrix read once for $k$ products #sym.arrow.r $I$ grows with $k$ (block Krylov, eigensolvers)
  - *Matrix-free*: recompute the stencil coefficients instead of loading them
]

#slide(title: [Parallel SpMV with OpenMP])[
  #grid(
    align: top,
    columns: (1.05fr, 1fr),
    gutter: 1.4em,
    [
      ```c
      // rp = row_ptr, ci = col_idx
      #pragma omp parallel for schedule(static)
      for (int i = 0; i < n; i++) {
        double s = 0.0;
        for (int k = rp[i]; k < rp[i+1]; k++)
          s += val[k] * x[ci[k]];
        y[i] = s;
      }
      ```
      #set text(size: 17pt)
      - Rows are independent: *no race* on $y$ in CSR
    ],
    [
      #set text(size: 17pt)
      - *Load balance*: static chunks of rows #sym.eq.not equal work for irregular matrices #sym.arrow.r `dynamic`/`guided`, or split rows by *number of non-zeros* (prefix sum of `row_ptr`)
      - *Bandwidth saturation*: a few cores already saturate a memory controller --- speed-up stops before all cores
      - *NUMA (non-uniform memory access) first touch*: initialize the arrays in parallel with the same distribution as the SpMV
      - Compare with #sw("STREAM"), not with a linear speed-up
    ],
  )
]

#slide(title: [On GPUs (overview)])[
  #set text(size: 18pt)
  - Very high bandwidth (several TB/s of HBM, high-bandwidth memory): SpMV is still memory-bound, but faster in absolute terms
  - One thread per row (CSR "scalar"): uncoalesced loads; one *warp* per row (CSR "vector"): better for long rows
  - ELL / SELL: consecutive threads read consecutive addresses #sym.arrow.r coalesced
  - Libraries: #sw("cuSPARSE"), #sw("rocSPARSE"), #sw("Ginkgo"), #sw("Kokkos Kernels")
  #v(0.4em)
  #note[Same lesson as on CPUs: performance = bytes moved #sym.div bandwidth. Format and ordering choose how many bytes are moved and how well.]
]

#slide(title: [Take-home messages])[
  #set text(size: 18pt)
  - Sparse matrices come from PDEs (structured, banded) and graphs (irregular, power-law)
  - COO to build, CSR to compute, CSC for direct solvers, ELL/SELL for SIMD and GPUs, BSR for blocks
  - SpMV has $I < 1\/6$: it is *memory-bound*; measure it in GB/s against #sw("STREAM")
  - The ordering of unknowns changes the speed through the access to $x$
  - OpenMP SpMV is easy (no race in CSR), but watch load balance and NUMA
]

// ======================================================================
// Part 4 -- Lab & next session
// ======================================================================
= Lab 2

#slide(title: [Lab 2 --- Sparse matrices and SpMV])[
  #set text(size: 17pt)
  #grid(
    align: top,
    columns: (1.2fr, 1fr),
    gutter: 1.6em,
    [
      0. Measure #sw("STREAM") bandwidth; bound for SpMV
      1. Generate 2D and 3D Poisson in COO
      2. COO #sym.arrow.r CSR with counting sort, sum duplicates
      3. Sequential CSR SpMV: bandwidth vs size
      4. OpenMP SpMV: scaling vs #sw("STREAM"), first touch
      5. Real matrices from #sw("SuiteSparse")\; RCM (reverse Cuthill--McKee) reordering (#sw("SciPy"))
      6. _(optional)_ ELLPACK
    ],
    [
      ```sh
      cd session2/lab/code
      make
      ./spmv stream
      ./spmv poisson2d:1000
      ./spmv matrix.mtx
      ./sweep.sh
      ```
      #muted[You only edit `sparse_student.c`. Every product is checked against a reference COO SpMV.]
    ],
  )
]

#slide(title: [Next session & before it])[
  #colhead[Next session: eigenvalue problems & SVD]
  - Power iteration, inverse iteration, Rayleigh quotient
  - Krylov methods for a few eigenpairs: Lanczos, Arnoldi --- built on your SpMV
  - Dense eigensolvers (QR algorithm) and the SVD

  #v(0.6em)
  #colhead[Before next session]
  - Finish Lab 2 steps 0--5; send the report and plots
  - Keep your CSR code: it is the base of Labs 3 to 8

  #v(1fr)
  #align(center)[#text(size: 26pt)[*Questions?*]]
  #v(1fr)
]


#software-slide()

// ======================================================================
// Appendix -- acronyms
// ======================================================================
#slide(title: [Acronyms (1/2) --- sparse formats and methods])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [COO], [coordinate format (row, column, value triplets)],
      [CSR], [compressed sparse row],
      [CSC], [compressed sparse column],
      [ELL], [ELLPACK format, named after the ELLPACK software for elliptic PDEs],
      [SELL-$C$-$sigma$], [sliced ELLPACK: slices of $C$ rows, sorted by length in windows of $sigma$ rows],
      [BSR], [block sparse row (block CSR)],
      [DIA], [diagonal format],
      [AIJ, BAIJ], [#sw("PETSc") names for CSR and block CSR ($a_(i j)$)],
    ),
    acronym-table(
      [SpMV], [sparse matrix--vector product],
      [SpMM], [sparse matrix #sym.times dense matrix (several vectors)],
      [GEMM], [general matrix--matrix multiply],
      [RCM], [reverse Cuthill--McKee (bandwidth-reducing ordering)],
      [FEM], [finite element method],
      [PDE], [partial differential equation],
      [dof], [degree of freedom (unknown per mesh node)],
      [SVD, QR], [singular value decomposition; $A = Q R$ factorization],
    ),
  )
]

#slide(title: [Acronyms (2/2) --- hardware, benchmarks, software])[
  #grid(
    align: top,
    columns: (1fr, 1fr),
    gutter: 1.4em,
    acronym-table(
      [CPU / GPU], [central / graphics processing unit],
      [SIMD], [single instruction, multiple data],
      [NUMA], [non-uniform memory access],
      [HBM], [high-bandwidth memory (stacked DRAM on GPUs)],
      [#sw("STREAM")], [benchmark of sustainable memory bandwidth (McCalpin); triad: $a = b + s c$],
      [#sw("HPL")], [High-Performance Linpack],
      [#sw("HPCG")], [High-Performance Conjugate Gradient],
    ),
    acronym-table(
      [#sw("PETSc")], [Portable, Extensible Toolkit for Scientific computation],
      [#sw("MKL")], [Intel Math Kernel Library (#sw("oneMKL"))],
      [#sw("cuSPARSE"), #sw("rocSPARSE")], [sparse libraries of NVIDIA (#sw("CUDA")) and AMD (#sw("ROCm"))],
      [#sw("CUDA")], [Compute Unified Device Architecture (NVIDIA)],
      [#sw("ROCm")], [AMD GPU computing platform (originally "Radeon Open Compute")],
      [MATLAB], [MATrix LABoratory],
      [#sw("SciPy")], [Scientific Python (`scipy.sparse`)],
    ),
  )
]
