# The coordinator rewrite, commit by commit

Branch `coordinator-steps`. Seven commits from `main`, each
branch is a fully working package, so they can be reviewed sequentially
and accepted up to the point you are comfortable. 

Notation follows the manuscript. 

## 1. `87a6216` Updates to Worker

Cleanup of the worker side: dense indicator matrices for the covariance blocks, 
cleanup of temporary files, tests for the CNV input validation, removal of the 
`.Rproj` file. Biggest piece here is the indicator matrices, which basically
streamlines and gathers logic that was repeated.

## 2. `7177652` Use a relative eigenvalue tolerance

The eigenvalue cutoff is likely overly strict given the scale of the 
eigenvalues. Added one helper, `.eigenCutoff()`, which returns a cutoff
that decided from the maximum eigenvalue. 

## 3. `fb09517` Compute the nonzero eigenvalues by blocked pivoted Cholesky

This is the biggest win and biggest change. We were not taking advantage
of the 'low rank' nature of $\Phi$. Added `.lowRankEigen()`,
which factors $\Phi = LL^\top$ by greedy blocked
pivoted Cholesky. The nonzero eigenvalues of $\Phi$ are then those of the 
$r \times r$ Gram matrix $L^\top L$. Cost is $O(n r^2)$ against $O(n^3)$, 
memory is $L$ and the Gram matrix. The
same routine serves dense, `Matrix` and FBM storage; `.eigen.*` differ only
in how they read columns. `.eigen()` now returns the nonzero eigenvalues
only. RSpectra, bigalgebra, bigmemory and rlang dependencies are dropped.

## 4. `8cec696` Read the active set from the diagonal and keep adjusted blocks dense

The active (non-zero) set is read from the diagonal. `Phi` is positive
semi-definite, so by Cauchy–Schwarz, a zero diagonal entry forces a zero row 
and column. `.activeCoordinates()` applies the
threshold to the length-weighted diagonal. The combine functions return
dense matrices, and the worker's `.adjustWorkerCov()` returns dense instead
of converting back to sparse. 

## 5. `33f4379` Add alignment-as-gather helpers and shared assembly fixtures

Defining alignment fragment by fragment: for
fed-fragment $j$ inside study fragment $\ell = m(j)$,
$\tilde V^{(k)}_{jj'} \propto V^{(k)}_{m(j), m(j')}$, and zero where the
study does not cover the fragment. That is an index operation.

 `.gridMap()` computes $m$ by `findInterval`;
`.studyBlock()` picks the shipped block for a pair of dosage classes and
its orientation (`DUPDEL` has DUP rows and DEL columns); `.gatherBlock()`,
`.denseBlock()` and `.diagonal()` are support. 

## 6. `402ed37` Assemble Phi in one pass for in-memory and file-backed studies

The gather of commit 5 means no aligned
copy is needed. And the per-study adjustment sums to a single product:
with $\tilde\Lambda^{(k)}$ the aligned adjustment block of study $k$ and
$\mathcal{Z} = [\tilde\Lambda^{(1)} \,|\, \cdots \,|\, \tilde\Lambda^{(K)}]$
placed side by side,
$\sum_k \tilde\Lambda^{(k)}\tilde\Lambda^{(k)\top} = \mathcal{Z}\mathcal{Z}^\top$,
and column stacking is exactly what keeps the cross-study terms out.
$\mathcal{Z}$ and the length weights are known before any block of `Phi`
is formed.

`.assemblePhi()` computes $\mathrm{SS}$ and
$\mathrm{diag}(\Phi)$ from $O(L)$ quantities per study, fixes the active
set by the rule of commit 4, allocates `Phi` once at the active size (a
matrix or a temporary FBM), and fills each quadrant in column blocks. 
`FedCONCUR()` is now validation, common grid, assembly,
eigenvalues, p-values. `Align.R`, `Sum.R`, `.combineDELDUP*` and
`.computeTSMeta` are removed with their tests.

## 7. `4f4709d` Make the study-level p-value in `get_SS()` optional

`get_SS(compute_pvalue = FALSE)` skips p-value calculations on request.

## 8. Notes

- Each commit passes its full suite on its own; accept through commit $k$
  by merging that hash.
- The two numerical choice: the cutoff of commit 2
  ($10^{-10}$ relative, floor $10^{-8}$), used both to stop the
  factorization and to filter eigenvalues; and the active-set threshold
  of commit 4 ($10^{-15}$ on the weighted diagonal).
