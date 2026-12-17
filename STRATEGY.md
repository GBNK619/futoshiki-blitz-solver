# Strategy

- **Bitmask domains:** each cell holds a bitmask of still-possible values
  (bit v = value v). Domains are seeded from the givens intersected with
  static bounds, so most cells start far narrower than 1..N.
- **Chain bounds:** the longest inequality chain below a cell gives its
  minimum value (length + 1); the longest chain above gives its maximum
  (N - length). Computed once per puzzle with a topological sweep of the
  inequality DAG.
- **Propagation to fixpoint:** row/column singleton elimination via
  per-row/column used-value masks (with duplicate detection), inequality
  bound propagation (for a < b, a keeps only values below max(domain b)
  and b only values above min(domain a), iterated so bounds walk along
  chains through empty cells), and hidden singles in every row/column.
  Any emptied domain or homeless value refutes the branch immediately.
- **MRV search:** branch on the undecided cell with the fewest remaining
  values, ties broken by inequality degree; values are tried in ascending
  order, keeping the solver deterministic. Strong propagation means
  sparsely-given 8x8 puzzles need very little guessing.
- **Speed details:** whole-file parse via `map(int, data.split())`,
  per-size geometry (row/column indices, units, bound masks) cached and
  shared across puzzles, domains copied as a flat list per branch.
  Pure Python 3.13 standard library, no imports beyond `os`/`sys`.
- **Coordinate base:** a 0 coordinate proves 0-based indexing and a
  coordinate equal to N proves 1-based; in the ambiguous middle range
  0-based is tried first with a 1-based fallback if unsatisfiable.

Validated locally before submission.
