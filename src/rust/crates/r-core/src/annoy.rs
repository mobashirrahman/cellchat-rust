//! The Annoy index that `BiocNeighbors::AnnoyParam()` builds and searches, reproduced bit for bit.
//!
//! Upstream's `computeRegionDistance` finds spatial neighbours with
//! `BiocNeighbors::queryKNN(..., BNPARAM = AnnoyParam())` and `findKNN(..., AnnoyParam())`. Annoy
//! is an *approximate* index, but in the build CellChat runs on (BiocNeighbors 1.20.x, Bioconductor
//! 3.18, vendored Annoy 1.17.0 via RcppAnnoy 0.0.18) it is **deterministic**: the random projections
//! come from a `Kiss64Random` seeded with its compiled-in default, the build is single-threaded,
//! and the search has no randomness at all. Two runs on the same input return the same bits, which
//! `docs/BENCHMARKS.md` measured. So the answer upstream gives is a fixed function of the input,
//! and this module computes that function.
//!
//! What is reproduced, from `BiocNeighbors/src/annoy/annoylib.h` and the package's own glue
//! (`annoy.cpp`, `build_annoy.cpp`, `query_knn.h`, `find_knn.h`):
//!
//! * `AnnoyIndex<int32_t, float, Euclidean, Kiss64Random, AnnoyIndexSingleThreadedBuildPolicy>`.
//!   The points are stored as **`f32`**: `std::copy` from R's doubles rounds to nearest, which is
//!   what `as f32` does.
//! * `NO_MANUAL_VECTORIZATION` is defined by BiocNeighbors, and the shipped `.so` contains no FMA
//!   and no AVX instructions (checked with `objdump`), so every distance and dot product is a
//!   left-to-right scalar `f32` loop. Rust does not contract `a * b + c` into an FMA, so writing
//!   the same expressions in the same order gives the same bits.
//! * `build(50)`: fifty trees, each from `_make_tree` with `two_means` splits, the three split
//!   attempts, the random-side fallback, and the "smaller child first" recursion order -- that order
//!   decides node numbering, and node numbering breaks ties in the search queue.
//! * `save` + `load`: BiocNeighbors writes the index to a temp file and reads it back, and `load`
//!   does **not** remember the roots -- it rediscovers them by scanning backwards from the end of
//!   the file for nodes whose descendant count equals the last node's, then drops one by a
//!   "hacky fix". The search starts from *those* roots, so the scan is reproduced literally,
//!   including the degenerate cases (one item; fewer items than fit in a leaf) where it finds a
//!   different number of roots than were built.
//! * `_get_all_nns`: a max-heap of `(priority, node)` pairs ordered as `std::pair` orders them,
//!   `search_k = (int)(search.mult * k + 0.5)` candidates, sort and dedupe by id, then the `k`
//!   smallest `(distance, id)` pairs.
//! * `findKNN`'s self-removal (`k + 1` neighbours, erase the first occurrence of the query point,
//!   else drop the last) and the zero padding `find_knn.h` leaves when fewer than `k` come back.
//!
//! Only the Euclidean metric is implemented, because that is the only one CellChat asks for.

use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// `AnnoyParam()`'s `ntrees` default.
pub const DEFAULT_NTREES: usize = 50;
/// `AnnoyParam()`'s `search.mult` default, which is `ntrees`.
pub const DEFAULT_SEARCH_MULT: f64 = 50.0;

// ---------------------------------------------------------------------------------- Kiss64Random

/// Annoy's `Kiss64Random`, with its default seed. All arithmetic wraps, as `uint64_t` does.
#[derive(Clone, Debug)]
pub struct Kiss64 {
    x: u64,
    y: u64,
    z: u64,
    c: u64,
}

impl Kiss64 {
    /// `Kiss64Random::default_seed`.
    pub const DEFAULT_SEED: u64 = 1_234_567_890_987_654_321;

    pub fn new(seed: u64) -> Self {
        Kiss64 {
            x: seed,
            y: 362_436_362_436_362_436,
            z: 1_066_149_217_761_810,
            c: 123_456_123_456_123_456,
        }
    }

    pub fn kiss(&mut self) -> u64 {
        // `z = 6906969069LL*z+1234567;` -- the signed literal converts to unsigned, so this is a
        // wrapping multiply.
        self.z = 6_906_969_069u64
            .wrapping_mul(self.z)
            .wrapping_add(1_234_567);
        self.y ^= self.y << 13;
        self.y ^= self.y >> 17;
        self.y ^= self.y << 43;
        let t = (self.x << 58).wrapping_add(self.c);
        self.c = self.x >> 6;
        self.x = self.x.wrapping_add(t);
        self.c = self.c.wrapping_add((self.x < t) as u64);
        self.x.wrapping_add(self.y).wrapping_add(self.z)
    }

    /// `kiss() & 1`.
    pub fn flip(&mut self) -> usize {
        (self.kiss() & 1) as usize
    }

    /// `kiss() % n`.
    pub fn index(&mut self, n: usize) -> usize {
        (self.kiss() % n as u64) as usize
    }
}

// ------------------------------------------------------------------------------- float kernels

/// `dot`: `s += x * y`, left to right, in `f32`.
#[inline]
fn dot(x: &[f32], y: &[f32]) -> f32 {
    let mut s = 0.0f32;
    for (a, b) in x.iter().zip(y) {
        s += a * b;
    }
    s
}

/// `euclidean_distance` (the generic template, not the AVX one): the *squared* distance.
#[inline]
fn sq_dist(x: &[f32], y: &[f32]) -> f32 {
    let mut d = 0.0f32;
    for (a, b) in x.iter().zip(y) {
        let t = a - b;
        d += t * t;
    }
    d
}

/// `std::min(a, b)`: `(b < a) ? b : a`. Spelled out because which operand is returned on a tie
/// decides the sign of a zero, and `f32::min` makes no promise about that.
#[inline]
fn cpp_min(a: f32, b: f32) -> f32 {
    if b < a {
        b
    } else {
        a
    }
}

/// `Euclidean::normalized_distance`: `sqrt(std::max(d, 0))`.
#[inline]
fn normalized_distance(d: f32) -> f32 {
    let m = if d < 0.0 { 0.0f32 } else { d };
    m.sqrt()
}

/// `_split_imbalance`, with its mixture of `float` and `double` reproduced:
/// `double ls = (float)size; float f = ls / (ls + rs + 1e-9); return std::max(f, 1 - f);`
#[inline]
fn split_imbalance(left: usize, right: usize) -> f64 {
    let ls = (left as f32) as f64;
    let rs = (right as f32) as f64;
    let f = (ls / (ls + rs + 1e-9)) as f32;
    let g = 1.0f32 - f;
    (if f < g { g } else { f }) as f64
}

// ------------------------------------------------------------------------------------- the index

/// One node of `Minkowski::Node<int32_t, float>`. The C++ node is a fixed-size blob whose
/// `children` array overflows into `v` for leaves; here the two roles are kept apart:
///
/// * an **item** (`n_descendants == 1`, id `< n_items`): `v` is the point, `children == [0, 0]`
///   (what `add_item` writes);
/// * a **leaf** (`2 <= n_descendants <= K`, or any root of a small index): `children` is the
///   whole descendant list, `v` unused;
/// * a **split**: `children` is two node ids, `v` the hyperplane normal and `a` its offset.
#[derive(Clone, Debug)]
struct Node {
    n_descendants: i32,
    a: f32,
    children: Vec<i32>,
    v: Vec<f32>,
}

/// An Annoy index as BiocNeighbors leaves it after `buildAnnoy` and `AnnoyIndex::load`.
#[derive(Clone, Debug)]
pub struct AnnoyIndex {
    f: usize,
    /// `_K`: the most descendants a leaf can list, `(_s - offsetof(Node, children)) / sizeof(S)`.
    /// With the node layout `{int32 n_descendants; float a; int32 children[2]; float v[f]}` that
    /// is `(16 + 4f - 8) / 4 = f + 2`.
    k_leaf: i32,
    /// `_n_items` as `load` sets it -- the descendant count of the last node, which is the item
    /// count in every non-degenerate case and is what the search compares against.
    n_items: i32,
    nodes: Vec<Node>,
    roots: Vec<i32>,
}

impl AnnoyIndex {
    /// `buildAnnoy(X)` followed by the `load` that every BiocNeighbors search does: add the `n`
    /// points of `coords` (`n * d`, row-major) as items `0..n`, build `ntrees` trees, append the
    /// root copies, then rediscover the roots the way `load` does.
    pub fn build(coords: &[f64], n: usize, d: usize, ntrees: usize) -> Self {
        assert_eq!(coords.len(), n * d, "coords must be n * d");
        let mut nodes: Vec<Node> = (0..n)
            .map(|i| Node {
                n_descendants: 1,
                a: 0.0,
                children: vec![0, 0],
                v: coords[i * d..i * d + d].iter().map(|&x| x as f32).collect(),
            })
            .collect();
        let k_leaf = d as i32 + 2;
        let mut b = Builder {
            f: d,
            k_leaf,
            n_items: n as i32,
            nodes: &mut nodes,
            rng: Kiss64::new(Kiss64::DEFAULT_SEED), // `_seed + thread_idx`, thread 0
        };
        // `thread_build(q = ntrees, 0, ...)`: one tree per pass over every item.
        let mut built_roots = Vec::with_capacity(ntrees);
        for _ in 0..ntrees {
            let indices: Vec<i32> = (0..n as i32)
                .filter(|&i| b.nodes[i as usize].n_descendants >= 1)
                .collect();
            built_roots.push(b.make_tree(&indices, true));
        }
        // "copy the roots into the last segment of the array".
        for &r in &built_roots {
            let copy = nodes[r as usize].clone();
            nodes.push(copy);
        }

        // `load`: scan from the end for the run of nodes sharing the last node's descendant count.
        let mut roots: Vec<i32> = Vec::new();
        let mut m: i32 = -1;
        for i in (0..nodes.len()).rev() {
            let k = nodes[i].n_descendants;
            if m == -1 || k == m {
                roots.push(i as i32);
                m = k;
            } else {
                break;
            }
        }
        // "hacky fix: since the last root precedes the copy of all roots, delete it".
        if roots.len() > 1 {
            let c0 = |i: i32| nodes[i as usize].children[0];
            if c0(roots[0]) == c0(*roots.last().unwrap()) {
                roots.pop();
            }
        }
        AnnoyIndex {
            f: d,
            k_leaf,
            n_items: m,
            nodes,
            roots,
        }
    }

    /// The number of items, as `get_n_items()` reports it after `load`.
    pub fn n_items(&self) -> usize {
        self.n_items.max(0) as usize
    }

    /// The roots the search starts from, in `load`'s order. Exposed for the tests that pin the
    /// degenerate root scans.
    pub fn roots(&self) -> &[i32] {
        &self.roots
    }

    /// `get_item`: the stored (`f32`) point.
    pub fn item(&self, i: usize) -> &[f32] {
        &self.nodes[i].v
    }

    /// `_get_all_nns(v, n, search_k)`: up to `n` `(id, distance)` pairs, nearest first, with the
    /// distance already through `normalized_distance` (so Euclidean, not squared) and in `f32`.
    pub fn get_all_nns(&self, v: &[f32], n: usize, search_k: i32) -> Vec<(i32, f32)> {
        assert_eq!(v.len(), self.f);
        let mut q: BinaryHeap<HeapEntry> = BinaryHeap::with_capacity(self.roots.len() * 2);
        // `search_k == -1` is never passed by BiocNeighbors, but it is part of the function.
        let search_k: usize = if search_k == -1 {
            n * self.roots.len()
        } else {
            search_k.max(0) as usize
        };
        for &r in &self.roots {
            q.push(HeapEntry(f32::INFINITY, r));
        }
        let mut nns: Vec<i32> = Vec::new();
        while nns.len() < search_k {
            let Some(HeapEntry(d, i)) = q.pop() else {
                break;
            };
            let nd = &self.nodes[i as usize];
            if nd.n_descendants == 1 && i < self.n_items {
                nns.push(i);
            } else if nd.n_descendants <= self.k_leaf {
                nns.extend_from_slice(&nd.children[..nd.n_descendants as usize]);
            } else {
                let margin = nd.a + dot(&nd.v, v);
                // `pq_distance(d, margin, child)`: child 0 sees `-margin`.
                q.push(HeapEntry(cpp_min(d, margin), nd.children[1]));
                q.push(HeapEntry(cpp_min(d, -margin), nd.children[0]));
            }
        }
        nns.sort_unstable();
        let mut cand: Vec<(f32, i32)> = Vec::with_capacity(nns.len());
        let mut last: i32 = -1;
        for &j in &nns {
            if j == last {
                continue;
            }
            last = j;
            let node = &self.nodes[j as usize];
            if node.n_descendants == 1 {
                cand.push((sq_dist(v, &node.v), j));
            }
        }
        let p = n.min(cand.len());
        // `std::partial_sort` by `std::pair` order. Ids are unique here, so the order is total and
        // the first `p` are the same whichever algorithm produces them.
        let by_pair = |a: &(f32, i32), b: &(f32, i32)| pair_cmp(a.0, a.1, b.0, b.1);
        if p == 1 {
            let best = cand.iter().copied().min_by(by_pair).unwrap();
            cand.clear();
            cand.push(best);
        } else if p > 0 {
            if p < cand.len() {
                cand.select_nth_unstable_by(p - 1, by_pair);
                cand.truncate(p);
            }
            cand.sort_unstable_by(by_pair);
        }
        cand.truncate(p);
        cand.into_iter()
            .map(|(d, j)| (j, normalized_distance(d)))
            .collect()
    }
}

/// `std::pair<float, int32_t>::operator<` as a total order. `partial_cmp` treats `-0.0 == 0.0`,
/// which is what `<` does; a `NaN` priority cannot arise from finite input and is ranked equal so
/// the comparator stays total.
#[inline]
fn pair_cmp(ad: f32, ai: i32, bd: f32, bi: i32) -> Ordering {
    ad.partial_cmp(&bd)
        .unwrap_or(Ordering::Equal)
        .then(ai.cmp(&bi))
}

/// An entry of `std::priority_queue<std::pair<float, int32_t>>`, which pops the *largest* pair.
#[derive(Clone, Copy, Debug)]
struct HeapEntry(f32, i32);

impl PartialEq for HeapEntry {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for HeapEntry {}
impl PartialOrd for HeapEntry {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for HeapEntry {
    fn cmp(&self, o: &Self) -> Ordering {
        pair_cmp(self.0, self.1, o.0, o.1)
    }
}

struct Builder<'a> {
    f: usize,
    k_leaf: i32,
    n_items: i32,
    nodes: &'a mut Vec<Node>,
    rng: Kiss64,
}

impl Builder<'_> {
    /// `_make_tree`. Node ids are handed out in the order the C++ increments `_n_nodes`, which is
    /// post-order with the smaller child first.
    fn make_tree(&mut self, indices: &[i32], is_root: bool) -> i32 {
        if indices.len() == 1 && !is_root {
            return indices[0];
        }
        let k = self.k_leaf as usize;
        if indices.len() <= k && (!is_root || self.n_items as usize <= k || indices.len() == 1) {
            let item = self.nodes.len() as i32;
            self.nodes.push(Node {
                n_descendants: if is_root {
                    self.n_items
                } else {
                    indices.len() as i32
                },
                a: 0.0,
                children: indices.to_vec(),
                v: Vec::new(),
            });
            return item;
        }

        let mut children_indices: [Vec<i32>; 2] = [Vec::new(), Vec::new()];
        // The scratch node `m` lives across the attempts, and the random-side fallback below
        // zeroes `v` but *not* `a`: its margin is then whatever offset the last attempt left.
        let mut m_v = vec![0.0f32; self.f];
        let mut m_a = 0.0f32;
        for _attempt in 0..3 {
            children_indices[0].clear();
            children_indices[1].clear();
            self.create_split(indices, &mut m_v, &mut m_a);
            for &j in indices {
                let side = self.side(&m_v, m_a, j);
                children_indices[side].push(j);
            }
            if split_imbalance(children_indices[0].len(), children_indices[1].len()) < 0.95 {
                break;
            }
        }
        while split_imbalance(children_indices[0].len(), children_indices[1].len()) > 0.99 {
            children_indices[0].clear();
            children_indices[1].clear();
            for z in m_v.iter_mut() {
                *z = 0.0;
            }
            for &j in indices {
                let s = self.rng.flip();
                children_indices[s].push(j);
            }
        }

        let flip = (children_indices[0].len() > children_indices[1].len()) as usize;
        let mut kids = [0i32; 2];
        for side in 0..2 {
            let s = side ^ flip;
            let sub = std::mem::take(&mut children_indices[s]);
            kids[s] = self.make_tree(&sub, false);
        }
        let item = self.nodes.len() as i32;
        self.nodes.push(Node {
            n_descendants: if is_root {
                self.n_items
            } else {
                indices.len() as i32
            },
            a: m_a,
            children: kids.to_vec(),
            v: m_v,
        });
        item
    }

    /// `Minkowski::side`: the sign of the margin, and a coin flip on an exact zero -- which
    /// consumes a random number, so it has to happen exactly when the C++ does it.
    fn side(&mut self, v: &[f32], a: f32, j: i32) -> usize {
        let y = &self.nodes[j as usize].v;
        let dot = a + dot(v, y);
        if dot != 0.0 {
            (dot > 0.0) as usize
        } else {
            self.rng.flip()
        }
    }

    /// `Euclidean::create_split`, with `two_means` inlined.
    fn create_split(&mut self, indices: &[i32], n_v: &mut [f32], n_a: &mut f32) {
        let count = indices.len();
        let i = self.rng.index(count);
        let mut j = self.rng.index(count - 1);
        j += (j >= i) as usize;
        let f = self.f;
        let mut p: Vec<f32> = self.nodes[indices[i] as usize].v.clone();
        let mut q: Vec<f32> = self.nodes[indices[j] as usize].v.clone();
        let mut ic: i32 = 1;
        let mut jc: i32 = 1;
        // `cosine` is false, so `norm` is the literal 1 and `!(norm > 0)` never skips.
        let norm = 1.0f32;
        for _ in 0..200 {
            let k = self.rng.index(count);
            let vk = &self.nodes[indices[k] as usize].v;
            let di = ic as f32 * sq_dist(&p, vk);
            let dj = jc as f32 * sq_dist(&q, vk);
            if di < dj {
                for z in 0..f {
                    p[z] = (p[z] * ic as f32 + vk[z] / norm) / (ic + 1) as f32;
                }
                ic += 1;
            } else if dj < di {
                for z in 0..f {
                    q[z] = (q[z] * jc as f32 + vk[z] / norm) / (jc + 1) as f32;
                }
                jc += 1;
            }
        }
        for z in 0..f {
            n_v[z] = p[z] - q[z];
        }
        // `Base::normalize`.
        let nrm = dot(n_v, n_v).sqrt();
        if nrm > 0.0 {
            for z in n_v.iter_mut() {
                *z /= nrm;
            }
        }
        // `n->a += -n->v[z] * (p->v[z] + q->v[z]) / 2;`
        *n_a = 0.0;
        for z in 0..f {
            *n_a += -n_v[z] * (p[z] + q[z]) / 2.0;
        }
    }
}

// ------------------------------------------------------------------- the BiocNeighbors wrappers

/// `Annoy::get_search_k`: `search_mult * K + 0.5`, converted to `int` by truncation.
pub fn search_k(search_mult: f64, k: usize) -> i32 {
    (search_mult * k as f64 + 0.5) as i32
}

/// The output of a BiocNeighbors k-NN search: `nobs * k`, row-major, one row per query.
///
/// `index` is **0-based** (BiocNeighbors returns it 1-based). Rows that came back short keep the
/// zero `find_knn.h` / `query_knn.h` initialised them with: index `0` -- which BiocNeighbors' `++`
/// turns into R's `1`, the first point -- and distance `0.0`.
#[derive(Clone, Debug, PartialEq)]
pub struct KnnResult {
    pub k: usize,
    pub index: Vec<usize>,
    pub distance: Vec<f64>,
}

/// `BiocNeighbors::queryKNN(X, query, k, BNPARAM = AnnoyParam())` with the defaults (50 trees,
/// `search.mult = 50`), after `.refine_k` (which caps `k` at `nrow(X)`; the cap is the caller's
/// to warn about). `k` must be at least 1, as `check_k` requires.
pub fn query_knn(index: &AnnoyIndex, query: &[f64], nq: usize, k: usize) -> KnnResult {
    let f = index.f;
    assert_eq!(query.len(), nq * f);
    assert!(k >= 1, "'k' must be positive");
    let sk = search_k(DEFAULT_SEARCH_MULT, k);
    let mut out = KnnResult {
        k,
        index: vec![0; nq * k],
        distance: vec![0.0; nq * k],
    };
    let mut holding = vec![0.0f32; f];
    for r in 0..nq {
        for z in 0..f {
            holding[z] = query[r * f + z] as f32;
        }
        let kept = index.get_all_nns(&holding, k, sk);
        for (c, (j, d)) in kept.into_iter().take(k).enumerate() {
            out.index[r * k + c] = j as usize;
            out.distance[r * k + c] = d as f64;
        }
    }
    out
}

/// `BiocNeighbors::findKNN(X, k, BNPARAM = AnnoyParam())` over every point, in order. `k` must
/// already be refined (`<= n - 1`) and at least 1.
///
/// Each point asks for `k + 1` neighbours with `search_k(k + 1)`, then the first occurrence of
/// itself is erased; if it is absent -- possible among exact duplicates -- the *last* neighbour is
/// dropped instead, as `Annoy::find_nearest_neighbors` does.
pub fn find_knn(index: &AnnoyIndex, k: usize) -> KnnResult {
    assert!(k >= 1, "'k' must be positive");
    let n = index.n_items();
    let sk = search_k(DEFAULT_SEARCH_MULT, k + 1);
    let mut out = KnnResult {
        k,
        index: vec![0; n * k],
        distance: vec![0.0; n * k],
    };
    for c in 0..n {
        let v = index.item(c).to_vec();
        let mut kept = index.get_all_nns(&v, k + 1, sk);
        if let Some(pos) = kept.iter().position(|&(j, _)| j as usize == c) {
            kept.remove(pos);
        } else {
            kept.pop();
        }
        for (s, (j, d)) in kept.into_iter().take(k).enumerate() {
            out.index[c * k + s] = j as usize;
            out.distance[c * k + s] = d as f64;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kiss64_first_draws_are_stable() {
        // Values computed by the C++ `Kiss64Random` with its default seed are pinned in the
        // golden corpus test; here only internal consistency: the generator is deterministic.
        let mut a = Kiss64::new(Kiss64::DEFAULT_SEED);
        let mut b = Kiss64::new(Kiss64::DEFAULT_SEED);
        for _ in 0..1000 {
            assert_eq!(a.kiss(), b.kiss());
        }
    }

    #[test]
    fn one_item_index_finds_it() {
        let idx = AnnoyIndex::build(&[1.0, 2.0], 1, 2, DEFAULT_NTREES);
        let r = query_knn(&idx, &[0.0, 0.0], 1, 1);
        assert_eq!(r.index, vec![0]);
        assert_eq!(r.distance[0], (5.0f32).sqrt() as f64);
    }

    #[test]
    fn imbalance_matches_hand_computation() {
        assert_eq!(split_imbalance(0, 10), 1.0);
        assert!(split_imbalance(5, 5) < 0.95);
    }
}
