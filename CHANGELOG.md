# Changelog

All notable changes to MultiXrank are documented in this file.

---

## [0.3.1] - 2026-12-17

This patch release fixes four directed-edge bugs in transition matrix construction, graph separation, and SIF export.

### Mathematical Context

MultiXrank implements Random Walk with Restart (RWR) on universal multilayer networks (*Baptista, González & Baudot, Communications Physics 5, 170, 2022*; DOI: `10.1038/s42005-022-00937-9`):

$$\mathbf{p}^{(t+1)} = (1 - r)\tilde{S}\mathbf{p}^{(t)} + r\mathbf{p}^{(0)}$$

Because `Multixrank.__random_walk_restart` (`multixrank/__init__.py`) multiplies $\tilde{S}\mathbf{p}^{(t)}$ and `TransitionMatrix` normalizes columns (`axis=0`), **columns of $\tilde{S}$ represent source states and rows represent target states**, and every non-dangling column must sum to $1$.

### Summary of Changes

| # | Area | Summary | Severity | Files Changed |
|---|---|---|---|---|
| 1 | Transition matrix | Fix reversed directed multiplex walks and non-stochastic directed monoplex + bipartite columns | **Critical (scientific)** | `multixrank/TransitionMatrix.py`, `ranking_default_directed*` snapshots |
| 2 | Transition matrix | Fix probability leakage (and `0/0` `NaN` guard) for zero-outdegree states when $L > 1, \delta = 0$ | **High (scientific)** | `multixrank/TransitionMatrix.py` |
| 3 | Graph construction | Separate undirected and directed graphs in `Multiplex` and `BipartiteAll` | **Medium (export/API)** | `multixrank/Multiplex.py`, `multixrank/BipartiteAll.py`, `ranking_default_top3.sif` |
| 4 | SIF export | Fix `KeyError`/`TypeError` crash in `Output.to_sif` on directed multiplex edges | **Medium (crash)** | `multixrank/Output.py` |
| 5 | Test suite | Add 13 analytical directed-edge unit tests covering all fixes and edge cases | Tests | `multixrank/tests/test_directed.py` |

> **Impact on undirected networks:** All existing undirected benchmarks (`airport` undirected configs, `biological`, and `hetionet`) produce bit-for-bit identical RWR scores because symmetric adjacency matrices satisfy $A^T = A$.

---

### Fixed

#### 1. Directed multiplex layers traversed backwards & directed monoplex + bipartite non-stochasticity (`multixrank/TransitionMatrix.py`)

* **What was wrong:**
  1. **Directed multiplex layers walked backwards ($v \to u$ instead of $u \to v$).**
     - `Multiplex.supra_adj_matrixcoo` calls `networkx.to_scipy_sparse_array(...)`, which uses NetworkX's convention: entry $A[u, v]$ represents edge $u \to v$ (row = source, column = target).
     - Although `MultiplexAll.supra_adj_matrix_list` (`multixrank/MultiplexAll.py:58`) already transposes each matrix (`supra_adj_matrixcoo.T`), `TransitionMatrix.transition_matrixcoo` (`multixrank/TransitionMatrix.py:22-24`) never read `self.multiplex_all.supra_adj_matrix_list` and instead rebuilt its own list from untransposed `multiplex_obj.supra_adj_matrixcoo`.
     - Consequently, `get_normalisation_alpha_alpha` normalized **in-degrees** and routed probability along reversed edges $v \to u$.
  2. **Directed monoplex + bipartite networks produced non-stochastic transition matrices (columns $> 1$ and $< 1$).**
     - While `get_normalisation_alpha_alpha` used untransposed `supra_adj_matrixcoo` (in-degree), `get_normalization_bipartite_alpha_beta` (`multixrank/TransitionMatrix.py:154`) *already* read `self.multiplex_all.supra_adj_matrix_list[beta]` (transposed, i.e., out-degree).
     - For any directed monoplex node with `in-degree > 0, out-degree == 0` connected to a bipartite edge, **both** intra-multiplex normalization and the `adjacency[k] == 0` bipartite rescaling branch fired, yielding column sums $> 1$ (probabilities no longer summed to $1$).
     - For any node with `in-degree == 0, out-degree > 0`, intra-multiplex weight was `0` while bipartite weight remained un-rescaled ($\sum_{\alpha \ne \beta} \lambda_{\alpha,\beta} < 1$), leaking probability mass.

* **Concrete before vs. after examples:**
  * **Directed monoplex `A -> B`, `A -> C`, seed `A`, $r = 0.7$:**
    * **Before:**
      $$M = \begin{pmatrix} 0 & 1 & 1 \\ 0 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}$$
      Scores: `A = 0.7, B = 0.0, C = 0.0` (and seeding from sink `B` wrongly diffused backwards into `A`).
    * **After:**
      $$M = \begin{pmatrix} 0 & 0 & 0 \\ 0.5 & 0 & 0 \\ 0.5 & 0 & 0 \end{pmatrix}$$
      Scores: `A = 0.7, B = 0.105, C = 0.105` (exact closed-form solution of $\mathbf{p} = (1-r)M\mathbf{p} + r\mathbf{p}_0$).
  * **Directed monoplex `A -> B` + undirected `X - Y` + bipartite `A - X`, `B - Y`, seed `B`:**
    * **Before:** Column sums `[0.5, 1.5, 1.0, 1.0]`, total RWR score sum **`1.1320625`**.
    * **After:** Column sums `[1.0, 1.0, 1.0, 1.0]`, total RWR score sum **`1.0`**.

* **Fix:** Replaced lines 22–24 of `multixrank/TransitionMatrix.py` with:
  ```python
  self.multiplexall_supra_adj_matrix_list = self.multiplex_all.supra_adj_matrix_list
  ```
  Because off-diagonal inter-layer coupling blocks $\frac{\delta}{L-1} I$ are symmetric, transposing the full supra-adjacency matrix transposes every intra-layer block $(1-\delta)A_l$ while keeping inter-layer coupling unchanged. Both `get_normalisation_alpha_alpha` and `get_normalization_bipartite_alpha_beta` now read the exact same transposed out-degree matrix.

---

#### 2. Probability leakage & `0/0` `NaN` for zero-outdegree states when $L > 1, \delta = 0$ (`multixrank/TransitionMatrix.py`)

* **What was wrong:**
  In `TransitionMatrix.get_normalization_bipartite_alpha_beta`:
  ```python
  if (self_L[beta] == 1) and (adjacency[k] == 0):
  ```
  1. **Probability leakage when $L > 1$ and $\delta = 0$:** When a multiplex has multiple layers with `delta: 0`, any node-layer state $k$ with zero outgoing intra-layer edges (e.g., a directed sink or a node absent from that layer) has `adjacency[k] == 0` in the diagonal block. Because `self_L[beta] != 1`, the rescaling branch (`lamb[alpha, beta] / norm`) was skipped, leaving column $k$ summing to $1 - \lambda_{\beta,\beta} < 1$ and leaking probability mass.
  2. **`0 / 0 = NaN` risk:** If `adjacency[k] == 0` and a state has bipartite links exclusively to multiplexes whose $\lambda_{\alpha,\beta} = 0$, `norm == 0` caused `self.lamb[alpha, beta] / norm` to evaluate to `NaN`.

* **Concrete before vs. after:**
  * **2-layer multiplex (`delta: 0`, layer 1 directed `A -> B`, layer 2 undirected `A - B`) + bipartite `B - X`, seed `B`:**
    * **Before:** Column sum for `B@l1` was `0.333333`, total RWR score sum `< 1.0`.
    * **After:** All 6 column sums equal `1.0`, total RWR score sum equals `1.0`.

* **Fix:**
  * Removed the redundant `self_L[beta] == 1` condition (`if adjacency[k] == 0:`). When $L > 1$ and $\delta > 0$, inter-layer coupling guarantees `adjacency[k] >= delta > 0`, so behavior for $\delta > 0$ is unchanged.
  * Added `elif norm == 0: diago_down[k] = 0` so zero-weight bipartite targets cleanly produce `0` transition probability instead of `NaN`.

---

#### 3. Directed and undirected graphs mixed in `Multiplex` and `BipartiteAll` (`multixrank/Multiplex.py`, `multixrank/BipartiteAll.py`)

* **What was wrong:**
  In NetworkX, `networkx.DiGraph` is a subclass of `networkx.Graph`, so `isinstance(G, networkx.Graph)` evaluates to **`True` for directed graphs**.
  1. `Multiplex.multigraph` (`multixrank/Multiplex.py:41`) checked `isinstance(layer.networkx, networkx.Graph)`, erroneously adding directed layers into the undirected `multigraph` (losing direction and duplicating them across `multigraph` and `multidigraph`).
  2. `BipartiteAll.graph` (`multixrank/BipartiteAll.py:36`) and `BipartiteAll.digraph` (`multixrank/BipartiteAll.py:49`) *both* checked `isinstance(bipartite_obj.networkx, networkx.Graph)`. As a result:
     - Directed bipartites were added into `graph` as undirected edges.
     - Undirected bipartites were added into `digraph`, causing `Output.to_sif` to emit **every undirected bipartite edge twice**.

* **Fix:**
  * `multixrank/Multiplex.py:41`: `if not layer.networkx.is_directed():`
  * `multixrank/BipartiteAll.py:36`: `if not bipartite_obj.networkx.is_directed():`
  * `multixrank/BipartiteAll.py:49`: `if bipartite_obj.networkx.is_directed():`

---

#### 4. `Output.to_sif` crash on directed multiplex edges (`multixrank/Output.py`)

* **What was wrong:**
  In `Output.to_sif` (`multixrank/Output.py:66-71`):
  ```python
  # Before
  for u, v, edgeidx in self.multiplexall.multidigraph.edges:
      if u in selected_nodes or v in selected_nodes:
          edge_data_dic = self.multiplexall.multigraph.get_edge_data(u, v)
          for edge_key in edge_data_dic:
              out_lst.append((u, edge_data_dic['network_key'], v))
  ```
  This crashed on every directed multiplex layer for two reasons:
  1. It queried `self.multiplexall.multigraph` instead of `self.multiplexall.multidigraph` (raising `TypeError: 'NoneType' object is not iterable` once directed edges were excluded from `multigraph`).
  2. It omitted `edgeidx`, so `get_edge_data(u, v)` returned a dict keyed by integer edge indices (`{0: {'network_key': ...}}`), raising `KeyError: 'network_key'` (and iterating over all `edge_key`s inside an outer `edgeidx` loop would also have duplicated parallel edges).

* **Fix:** Aligned symmetrically with the undirected multiplex loop (`lines 61–64`):
  ```python
  # After
  for u, v, edgeidx in self.multiplexall.multidigraph.edges:
      if (u in selected_nodes) or (v in selected_nodes):
          edge_data_dic = self.multiplexall.multidigraph.get_edge_data(u, v, edgeidx)
          out_lst.append((u, edge_data_dic['network_key'], v))
  ```

---

### Tests & Updated Snapshots

* **Added `multixrank/tests/test_directed.py` (13 self-contained analytical unit tests):**
  * Directed unweighted (`10`) and weighted (`11`) monoplex forward traversal and backward blocking.
  * Directed layer inside a multi-layer multiplex ($\delta = 0.5$ and $\delta = 0$), both standalone and coupled via bipartites.
  * Column-stochasticity of directed monoplex + bipartite networks and $\delta > 0$ directed sink split ($1 - \lambda$ inter-layer vs. $\lambda$ bipartite).
  * `norm == 0` guard when a zero-outdegree state connects only to $\lambda = 0$ bipartite targets.
  * One-way (`10`), weighted (`11`), and simultaneous two-way directed bipartites (`m1 -> m2` and `m2 -> m1`).
  * `Multiplex.multigraph`/`multidigraph` and `BipartiteAll.graph`/`digraph` separation.
  * `Output.to_sif` with directed multiplex + bipartite edges, parallel directed edges across layers (`edgeidx > 0`), mutual directed edges (`A -> B` and `B -> A`), and `top=k` node filtering.

* **Updated directed airport snapshots (`multixrank/tests/test_data/airport/outdir_bak/ranking_default_directed*`):**
  * In `config_minimal_directed.yml`, directed layer `multiplex/1/FR3.tsv` has edges `7 -> {8, 169, 199, 307, 326, 403, 433}` from seed `7`.
  * **Before:** Nodes `403` (`indegree=2, outdegree=0`) and `433` (`indegree=1, outdegree=0`), which appear only in `FR3.tsv`, erroneously received score **`0.0`** under the backwards walk.
  * **After:** Nodes `403` and `433` receive positive scores (`0.0010566` and `0.0010524`, ranked #6 and #7), re-ranking propagates consistently through bipartites to `multiplex_2.tsv` and `multiplex_3.tsv`, all transition column sums equal `1.0`, and RWR scores match a direct linear solve $(I - (1-r)\tilde{S})\mathbf{p} = r\mathbf{p}_0$ within `1.08e-11` (total score sum `1.0`).
  * Updated directories: `ranking_default_directed/`, `ranking_default_directed_degree/`, and `ranking_default_directed_degree_top5/`.

* **Updated SIF snapshot (`multixrank/tests/test_data/airport/outdir_bak/ranking_default_top3.sif`):**
  * `config_minimal.yml` contains only undirected bipartites. In the previous 237-line snapshot, lines 98–167 were the 70 undirected bipartite edges from `bipartiteall.graph` and lines 168–237 were exact duplicates mistakenly emitted by `bipartiteall.digraph`.
  * Lines 1–167 remain unchanged byte-for-byte; the 70 duplicate lines (168–237) were removed.

### Verification

Run the full unit test suite:

```bash
python3 -m unittest discover -s multixrank/tests -v
```

* `test_airport`: 19/19 passed
* `test_biological`: 4/4 passed
* `test_directed`: 13/13 passed
* `test_hetionet`: 1/1 passed
* **Total: 37/37 tests passing (`OK`)**
