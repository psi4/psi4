import itertools

import numpy as np
import pytest
from psi4.core import Dimension, Matrix, Slice, doublet, eigen_map, eigen_maps, matrix_from_eigen
import psi4
from utils import compare_arrays

pytestmark = [pytest.mark.psi, pytest.mark.api, pytest.mark.quick]

def check_dense_mat(m, exp_r, exp_c, exp_name=None):
    assert m.rows() == exp_r
    assert m.cols() == exp_c
    if exp_name is not None:
        assert m.name == exp_name
    assert m.symmetry() == 0
    assert m.nirrep() == 1


def check_block_sparse_mat(m, exp_nirrep, exp_rdim, exp_cdim, exp_name=None, exp_sym=0):
    assert m.symmetry() == exp_sym
    assert m.nirrep() == exp_nirrep
    assert m.rowdim() == exp_rdim
    assert m.coldim() == exp_cdim
    for row_irr in range(m.nirrep()):
        col_irr = row_irr ^ m.symmetry()
        r, c = m.nph[row_irr].shape
        assert r == exp_rdim[row_irr]
        assert c == exp_cdim[col_irr]

    if exp_name is not None:
        assert m.name == exp_name


def test_constructors():
    int_row = 10
    int_col = 20
    # int row/col
    m1 = Matrix(int_row, int_col)
    check_dense_mat(m1, int_row, int_col)

    # int row/col w/ name
    m2 = Matrix("m2", int_row, int_col)
    check_dense_mat(m2, int_row, int_col, "m2")

    dim_row = Dimension([3, 2, 1, 4])
    dim_col = Dimension([4, 2, 0, 2])
    # dim row/col (default sym)
    m3 = Matrix("m3", dim_row, dim_col)
    check_block_sparse_mat(m3, 4, dim_row, dim_col, "m3")

    # dim row/col symm specified
    m4 = Matrix("m4", dim_row, dim_col, 2)
    check_block_sparse_mat(m4, 4, dim_row, dim_col, "m4", 2)


def build_random_mat(rdim, cdim, symmetry=0):
    m = Matrix("test", rdim, cdim, symmetry)
    for h in range(m.nirrep()):
        block_shape = (m.rows(h), m.cols(h ^ m.symmetry()))
        m.nph[h][:, :] = np.random.randn(*block_shape)
    return m


def generate_result(a, b, transa, transb):
    """Generate the result of a doublet operation

    This function computes op(A) x op(B) by:
           -> Loop over blocks of C (i_c):
            1. Determine which block of A (i_a) is needed
            2. Determine which block of B (i_b) is needed
            3. Compute: C[i_c] = op(A[i_a]) x op(B[i_b])

    This a bit different than the code in `Matrix::gemm` which does:
           -> Loop over Blocks of A (i_a)
            1. Determine which block of B (i_b) is needed
            2. Determine which block of C (i_c) is the target
            3. C[i_c] = op(A[i_a]) x op(B[i_b])

    I chose to work out how to do it both ways so that this test is a bit
    stronger than just saying see I translated the function into python and both give the same result.
    """
    GA = a.symmetry()
    GB = b.symmetry()
    GC = GA ^ GB
    c_shapes = []
    players = []
    a_blocks = a.to_array()
    b_blocks = b.to_array()
    if isinstance(a_blocks, np.ndarray):
        a_blocks = [a_blocks]
    if isinstance(b_blocks, np.ndarray):
        b_blocks = [b_blocks]
    c_blocks = []
    if transa:
        c_rowdim = a.coldim()
        link_dim_a = a.rowdim()
    else:
        c_rowdim = a.rowdim()
        link_dim_a = a.coldim()
    if transb:
        c_coldim = b.rowdim()
        link_dim_b = b.coldim()
    else:
        c_coldim = b.coldim()
        link_dim_b = b.rowdim()

    def rowsym(G, h):
        "rowsym of block h for matrix that transforms a G"
        return h

    def colsym(G, h):
        "colsym of block h for a matrix that transforms as G"
        return G ^ h

    for c_blk_idx in range(a.nirrep()):
        c_shapes.append((c_rowdim[rowsym(GC, c_blk_idx)], c_coldim[colsym(GC, c_blk_idx)]))
        # require a_blk_idx st rowsym(C, c_blk_idx) == rowsym(op(A), a_blk_idx)
        if transa:
            # if op(A) = A^T, rowsym(A^t, a_blk_idx) = colsym(A, a_blk_idx)
            # rowsym(C, c_blk_idx) = c_blk_idx
            # c_blk_idx = colsym(A, a_blk_idx)
            # c_blk_idx = GA ^ a_blk_idx
            # a_blk_idx = GA ^ c_blk_idx
            # a_blk_idx = colsym(GA, c_blk_idx)
            a_blk_idx = colsym(GA, c_blk_idx)
        else:
            # if op(A), rowsym(op(A), a_blk_idx) = a_blk_idx
            # rowsym(C, c_blk_idx) = a_blk_idx
            # c_blk_idx = a_blk_idx
            a_blk_idx = c_blk_idx

        # require b_blk_idx st colsym(C, c_blk_idx) == colsym(op(B), b_blk_idx)
        if transb:
            # if op(B) = B^T, colsym(op(B), b_blk_idx) = rowsym(B, b_blk_idx)
            # colsym(C, c_blk_idx) = rowsym(B, b_blk_idx)
            # colsym(C, c_blk_idx) = b_blk_idx
            b_blk_idx = colsym(GC, c_blk_idx)
        else:
            # op(B) = B, colsym(op(B), b_blk_idx) = colsym(B, b_blk_idx)
            # colsym(C, c_blk_idx) = colsym(B, b_blk_idx)
            # colsym(C, c_blk_idx) = GB ^ b_blk_idx
            # b_blk_idx = colsym(C, c_blk_idx) ^ GB
            b_blk_idx = colsym(GC, c_blk_idx) ^ GB
        players.append((a_blocks[a_blk_idx], b_blocks[b_blk_idx]))

    for c_blk_idx in range(a.nirrep()):
        # to compute C[c_blk_idx] we take:
        # op(A[a_blk_idx]) x op(B[b_blk_idx])
        a_blk, b_blk = players[c_blk_idx]
        if transa:
            op_a_blk = a_blk.T
        else:
            op_a_blk = a_blk
        if transb:
            op_b_blk = b_blk.T
        else:
            op_b_blk = b_blk
        # we can make sure the shapes match up
        op_a_r, op_a_c = op_a_blk.shape
        op_b_r, op_b_c = op_b_blk.shape
        # assert op_a_c == op_b_r, "block matmul: col(op(A)) != row(op(B)) [A: {}x{} op:{}] [B: {}x{} op:{}]".format(a.rowspi(a)
        c_blk_r, c_blk_c = c_shapes[c_blk_idx]
        # assert op_a_r == c_blk_r, "block matmul: row(op(A)) != row(C)"
        # assert op_b_c == c_blk_c, "block matmul: col(op(B)) != col(C)"
        c_blocks.append(np.dot(op_a_blk, op_b_blk))

    return c_blocks


def name_doublet_test(ni, Ga, Gb, at, bt, sq_or_rec):
    gsz = ni
    if at:
        a_name = "A^T"
    else:
        a_name = "A  "
    if bt:
        b_name = "B^T"
    else:
        b_name = "B  "
    return f"  N(G){gsz} || G(A): {Ga} || G(B): {Gb} || doublet({a_name} x {b_name}) || {sq_or_rec.upper()}"


dim_choices1 = [2, 3, 4, 5, 6, 7, 8, 9]
dim_choices2 = [x + 1 for x in dim_choices1]
doublet_args = []
group_size = 4
for group_size in [1, 2, 4, 8]:
    d1 = Dimension([dim_choices1[x] for x in range(group_size)])
    d2 = Dimension([dim_choices2[x] for x in range(group_size)])

    a11_set = [(d1, d1, H) for H in range(group_size)]
    b11_set = [(d1, d1, H) for H in range(group_size)]

    for aargs, bargs, at, bt in itertools.product(a11_set, b11_set, [True, False], [True, False]):
        adl, adr, Ga = aargs
        bdl, bdr, Gb = bargs
        doublet_args.append((group_size, adl, adr, Ga, bdl, bdr, Gb, at, bt, 'square'))
    a12_set = [(d1, d2, H) for H in range(group_size)]
    b12_set = [(d1, d2, H) for H in range(group_size)]
    b21_set = [(d2, d1, H) for H in range(group_size)]

    for aargs, bargs, t in itertools.product(a12_set, b21_set, [False, True]):
        doublet_args.append((group_size, *aargs, *bargs, t, t, 'rectangular'))

    for aargs, bargs, at in itertools.product(a12_set, b12_set, [False, True]):
        bt = not at
        doublet_args.append((group_size, *aargs, *bargs, at, bt, 'rectangular'))


# If I try to prebuild the mats I run out of memory very fast, so I build the params, and create the mat w/in the test
@pytest.mark.parametrize("adl,adr,Ga,bdl,bdr,Gb,at,bt", [
    pytest.param(adl, adr, Ga, bdl, bdr, Gb, at, bt, id=name_doublet_test(ni, Ga, Gb, at, bt, sqrec))
    for ni, adl, adr, Ga, bdl, bdr, Gb, at, bt, sqrec in doublet_args
])
def test_doublets(adl, adr, Ga, bdl, bdr, Gb, at, bt):
    a = build_random_mat(adl, adr, Ga)
    b = build_random_mat(bdl, bdr, Gb)
    res = doublet(a, b, at, bt)
    expected = generate_result(a, b, at, bt)
    assert res.symmetry(
    ) == a.symmetry() ^ b.symmetry(), f"Symm mismatch {a.symmetry()} x {b.symmetry()} != {res.symmetry()}"
    res_blocks = res.to_array()
    if isinstance(res_blocks, np.ndarray):
        res_blocks = [res_blocks]
    block_checks = []
    for blk_idx in range(res.nirrep()):
        assert compare_arrays(expected[blk_idx], res_blocks[blk_idx], 8, f"Block[{blk_idx}]")

def test_transform():
    # transformed = transformer.T @ original @ transformer
    rdim = Dimension([3, 2])
    cdim = Dimension([4, 5])
    original = build_random_mat(rdim, rdim, 1)

    # Test case that transformed resize needed.
    transformer = build_random_mat(rdim, cdim)
    transformed = original.clone()
    transformed.transform(transformer)
    assert compare_arrays((transformer.nph[0]).T @ original.nph[0] @ transformer.nph[1], transformed.nph[0]) 
    assert compare_arrays((transformer.nph[1]).T @ original.nph[1] @ transformer.nph[0], transformed.nph[1])

    # Test case that transformed resize not needed.
    transformer = build_random_mat(rdim, rdim)
    transformed = original.clone()
    transformed.transform(transformer)
    assert compare_arrays((transformer.nph[0]).T @ original.nph[0] @ transformer.nph[1], transformed.nph[0]) 
    assert compare_arrays((transformer.nph[1]).T @ original.nph[1] @ transformer.nph[0], transformed.nph[1])

def test_back_transform():
    # transformed = transformer @ original @ transformer.T
    rdim = Dimension([3, 2])
    cdim = Dimension([4, 5])
    original = build_random_mat(cdim, cdim, 1)

    # Test case that transformed resize needed.
    transformer = build_random_mat(rdim, cdim)
    transformed = original.clone()
    transformed.back_transform(transformer)
    assert compare_arrays(transformer.nph[0] @ original.nph[0] @ (transformer.nph[1]).T, transformed.nph[0]) 
    assert compare_arrays(transformer.nph[1] @ original.nph[1] @ (transformer.nph[0]).T, transformed.nph[1])

    # Test case that transformed resize not needed.
    transformer = build_random_mat(cdim, cdim)
    transformed = original.clone()
    transformed.back_transform(transformer)
    assert compare_arrays(transformer.nph[0] @ original.nph[0] @ (transformer.nph[1]).T, transformed.nph[0]) 
    assert compare_arrays(transformer.nph[1] @ original.nph[1] @ (transformer.nph[0]).T, transformed.nph[1])

def test_get_matrix():
    # Use get_matrix to extract a block of a non-totally symmetric matrix.
    dim = Dimension([3, 2])
    mat = Matrix("Name", dim, dim, 1)
    new_dim = Dimension([2, 1])
    control_mat = Matrix("Name", new_dim, new_dim, 1)
    i = 0
    for j in range(3):
        for k in range(2):
            # Populate both non-zero irreps of the original matrix.
            mat.set(0, j, k, i)
            mat.set(1, k, j, 10 + i)
            # Populate the parts we extract of both non-zero irreps, for the control matrix.
            if i in {0, 2}:
                control_mat.set(0, j, k, i)
                control_mat.set(1, k, j, 10 + i)
            i += 1
    new_slice = Slice(Dimension([0, 0]), new_dim)
    new_mat = Matrix("Name", new_dim, new_dim, 1)
    block = mat.get_block(new_slice, new_slice)
    assert psi4.compare_matrices(control_mat, block)

def test_set_matrix():
    # Use set_matrix to zero a block of a non-totally symmetric matrix.
    dim = Dimension([3, 2])
    mat = Matrix("Name", dim, dim, 1)
    control_mat = Matrix("Name", dim, dim, 1)
    i = 0
    for j in range(3):
        for k in range(2):
            # Populate both non-zero irreps, for the original matrix.
            mat.set(0, j, k, i)
            mat.set(1, k, j, 10 + i)
            # Populate the parts we don't zero of both non-zero irreps, for the control matrix.
            if i not in {0, 2}:
                control_mat.set(0, j, k, i)
                control_mat.set(1, k, j, 10 + i)
            i += 1
    new_dim = Dimension([2, 1])
    new_slice = Slice(Dimension([0, 0]), new_dim)
    new_mat = Matrix("Name", new_dim, new_dim, 1)
    mat.set_block(new_slice, new_slice, new_mat)
    assert psi4.compare_matrices(mat, control_mat)

def test_transpose_this():
    dim1 = Dimension([3, 2])
    dim2 = Dimension([5, 7])
    mat = Matrix("Name", dim1, dim2, 1)
    with pytest.raises(RuntimeError):
        mat.transpose_this()

def test_transpose():
    dim1 = Dimension([2, 3])
    dim2 = Dimension([4, 1])
    mat = Matrix("Matrix", dim1, dim2, 1)
    transposed_mat = Matrix("Transposed Matrix", dim2, dim1, 1)
    i = 0
    for j in range(2):
        for k in range(1):
            mat.set(0, j, k, i)
            transposed_mat.set(1, k, j, i)
            i += 1
    for j in range(3):
        for k in range(4):
            mat.set(1, j, k, i)
            transposed_mat.set(0, k, j, i)
            i += 1
    assert psi4.compare_matrices(mat.transpose(), transposed_mat)

def test_apply_symmetry_validation():
    dim1 = Dimension([2, 2])
    mat = Matrix("Matrix", dim1, dim1)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat, mat)
    assert "first matrix must only have the totally symmetric irrep" in str(err.value)
    dim8 = Dimension([])
    mat10 = Matrix("Matrix", dim8, dim8)
    dim2 = Dimension([4])
    mat2 = Matrix("Matrix", dim2, dim2)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat2, mat10)
    assert "AO->SO matrix needs irreps" in str(err.value)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat2, mat)
    assert "Sizes are not compatible" in str(err.value)
    dim7 = Dimension([3])
    mat9 = Matrix("Matrix", dim2, dim7)
    dim3 = Dimension([4, 4])
    mat3 = Matrix("Matrix", dim3, dim3)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat9, mat3)
    assert "Sizes are not compatible" in str(err.value)
    dim4 = Dimension([1, 1, 1, 1])
    dim5 = Dimension([4, 4, 4, 4])
    mat4 = Matrix("Matrix", dim5, dim4)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat2, mat4)
    assert "need same number of irreps" in str(err.value)
    mat5 = Matrix("Matrix", dim3, dim1)
    with pytest.raises(RuntimeError) as err:
        mat3.apply_symmetry(mat2, mat5)
    assert "target matrix's colspi must match transformer's colspi" in str(err.value)
    with pytest.raises(RuntimeError) as err:
        mat5.apply_symmetry(mat2, mat5)
    assert "target matrix's rowspi must match transformer's colspi" in str(err.value)
    mat6 = Matrix("Matrix", dim3, dim1, 1)
    with pytest.raises(RuntimeError) as err:
        mat.apply_symmetry(mat2, mat6)
    assert "must be totally symmetric" in str(err.value)
    dim6 = Dimension([4, 3, 5, 4])
    mat7 = Matrix("Matrix", dim6, dim4)
    mat8 = Matrix("Matrix", dim4, dim4)
    with pytest.raises(RuntimeError) as err:
        mat8.apply_symmetry(mat2, mat7)
    assert "all transformer rows need" in str(err.value)

def test_apply_symmetry_correct():
    SYM = 1
    SOS = [2, 1, 3, 1]
    so_dim = Dimension(SOS)
    ao_dim = Dimension([so_dim.sum()])
    aotoso_dim = Dimension([so_dim.sum()] * so_dim.n())
    ao_mat = build_random_mat(ao_dim, ao_dim, 0)
    aotoso_mat = build_random_mat(aotoso_dim, so_dim)
    so_mat = Matrix("SO Matrix", so_dim, so_dim, SYM)
    so_mat.apply_symmetry(ao_mat, aotoso_mat)
    for h in range(so_dim.n()):
        expected = np.einsum("mp, mn, nq -> pq", aotoso_mat.nph[h], ao_mat.np, aotoso_mat.nph[h ^ SYM])
        assert compare_arrays(so_mat.nph[h], expected) 

@pytest.mark.parametrize("alpha", [-0.5, -1.0, 0.5, 2.0])
def test_power(alpha):
    """Matrix.power against numpy per irrep; for alpha < 0 the eigenvalues below cutoff * max are dropped."""
    rng = np.random.default_rng(7)
    blocks = []
    for n, n_null in ((1, 0), (7, 0), (40, 5 if alpha < 0 else 0)):
        Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
        evals = np.concatenate([np.full(n_null, 1.0e-15), np.geomspace(1.0e-6, 10.0, n - n_null)])
        blocks.append((Q * evals) @ Q.T)

    mat = Matrix.from_array(blocks)
    remaining = mat.power(alpha, 1.0e-12)

    for h, A in enumerate(blocks):
        w, V = np.linalg.eigh(A)
        keep = w > 1.0e-10 if alpha < 0 else np.ones_like(w, dtype=bool)
        ref = (V[:, keep] * np.abs(w[keep])**alpha) @ V[:, keep].T
        assert remaining[h] == keep.sum()
        assert np.allclose(mat.nph[h], ref, rtol=0, atol=1.0e-8 * np.abs(ref).max())


def test_eigen_map_product():
    """eigen_map(P) @ eigen_map(Q) == eigen_map(P @ Q) for non-square matrices."""
    rng = np.random.default_rng(42)
    P = Matrix.from_array(rng.standard_normal((3, 5)))
    Q = Matrix.from_array(rng.standard_normal((5, 2)))
    assert P.rows() != P.cols()
    assert Q.rows() != Q.cols()

    product = doublet(P, Q)
    assert product.rows() != product.cols()
    assert compare_arrays(eigen_map(P) @ eigen_map(Q), eigen_map(product))


def test_eigen_map_edit_propagates():
    """Edits through eigen_map(M) mutate the underlying Matrix."""
    M = Matrix.from_array(np.arange(15, dtype=float).reshape(3, 5))
    eigen_map(M)[2, 4] = 42.0
    assert M.get(2, 4) == 42.0


def test_eigen_maps_product():
    """eigen_maps(P)[h] @ eigen_maps(Q)[h] == eigen_maps(P @ Q)[h] for non-square blocks."""
    rng = np.random.default_rng(43)
    P = Matrix.from_array([rng.standard_normal((2, 4)), rng.standard_normal((3, 5))])
    Q = Matrix.from_array([rng.standard_normal((4, 3)), rng.standard_normal((5, 2))])
    assert P.nirrep() == Q.nirrep() == 2

    product = doublet(P, Q)
    P_maps = eigen_maps(P)
    Q_maps = eigen_maps(Q)
    PQ_maps = eigen_maps(product)
    assert len(P_maps) == len(Q_maps) == len(PQ_maps) == 2
    for h in range(2):
        assert P_maps[h].shape[0] != P_maps[h].shape[1]
        assert Q_maps[h].shape[0] != Q_maps[h].shape[1]
        assert PQ_maps[h].shape[0] != PQ_maps[h].shape[1]
        assert compare_arrays(P_maps[h] @ Q_maps[h], PQ_maps[h])


def test_eigen_maps_edit_propagates():
    """Edits through eigen_maps(M)[h] mutate the corresponding irrep block of M."""
    M = Matrix("M", Dimension([2, 3]), Dimension([4, 5]))
    maps = eigen_maps(M)
    assert len(maps) == M.nirrep() == 2
    maps[1][2, 4] = 42.0
    assert M.get(1, 2, 4) == 42.0


def test_matrix_from_eigen():
    """matrix_from_eigen copies an Eigen matrix into a Psi4 Matrix."""
    eigen_mat = np.arange(15, dtype=float).reshape(3, 5)
    expected = Matrix.from_array(eigen_mat.copy())
    mat = matrix_from_eigen(eigen_mat)
    assert psi4.compare_matrices(mat, expected)

    # matrix_from_eigen makes a copy; changing the Eigen source does not affect the Matrix.
    eigen_mat[1, 2] = -99.0
    assert psi4.compare_matrices(mat, expected)
