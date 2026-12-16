"""Use small known networks to exercise BenGRN without external downloads."""

import numpy as np
import pandas as pd
import pytest
from anndata import AnnData
from grnndata import GRNAnnData
from scipy.sparse import csr_matrix

from bengrn import BenGRN, compute_genie3, compute_pr, get_GT_db, train_classifier


@pytest.mark.parametrize("sparse", [False, True])
def test_perfect_ranking(sparse):
    """Two positives among six non-self edges give threefold enrichment."""
    truth = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    matrix = csr_matrix(truth) if sparse else truth
    metrics = compute_pr(matrix, matrix, doplot=False)
    assert metrics["precision"] == metrics["recall"] == 1
    assert metrics["ap"] == 1
    assert metrics["epr"] == pytest.approx(3)
    assert metrics["odd_ratio"] == np.inf


def test_partial_ranking():
    """For hits at ranks one and three AP is (1 + 2/3) / 2."""
    truth = np.array([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    scores = np.array([[0, 0.9, 0.8], [0, 0, 0.7], [0, 0, 0]])
    metrics = compute_pr(scores, truth, doplot=False)
    assert metrics["precision"] == pytest.approx(2 / 3)
    assert metrics["recall"] == 1
    assert metrics["ap"] == pytest.approx(5 / 6)
    assert metrics["epr"] == pytest.approx(1.5)
    assert metrics["odd_ratio"] == pytest.approx(3)
    assert 0 < metrics["auprc"] <= 1


def test_invalid_reference():
    with pytest.raises(ValueError, match="shape"):
        compute_pr(np.zeros((2, 2)), np.zeros((3, 3)))
    with pytest.raises(ValueError, match="positive edges"):
        compute_pr(np.zeros((2, 2)), np.zeros((2, 2)))


@pytest.mark.parametrize("tree_method", ["RF", "ET"])
def test_genie3(tree_method):
    """Constant genes and sparse counts are valid inputs to both ensembles."""
    counts = np.arange(12)
    adata = AnnData(
        csr_matrix(np.column_stack([counts, counts * 2, counts * 0])),
        var=pd.DataFrame({"symbol": ["A", "B", "C"]}, index=["a", "b", "c"]),
    )
    grn = compute_genie3(adata, nthreads=1, ntrees=4, tree_method=tree_method, K="all")
    assert grn.grn.loc["A", "B"] > 0
    np.testing.assert_array_equal(np.diag(grn.grn), 0)
    assert (grn.grn["C"] == 0).all()


def test_classifier_reference_order():
    """A head matching the reference exactly should recover all held-out links."""
    symbols = ["C", "A", "D", "B"]
    var = pd.DataFrame({"symbol": symbols}, index=symbols)
    truth = np.roll(np.eye(4), 1, axis=1)
    data = np.ones((2, 4))
    reference = GRNAnnData(data, var=var, grn=truth)
    heads = np.stack([truth, np.zeros_like(truth)], axis=-1)
    network = GRNAnnData(data, var=var, grn=heads)
    predicted, metrics, _ = train_classifier(
        network, other=reference, train_size=0.5, doplot=False
    )
    np.testing.assert_array_equal(predicted.varp["classified"], truth)
    assert metrics["precision"] == metrics["recall"] == 1
    predicted.varp["GRN"] = predicted.varp["classified"]
    result = BenGRN(predicted, doplot=False).compare_to(other=reference)
    assert result["precision"] == result["recall"] == 1


def test_bundled_omnipath():
    """The default classifier reference must ship in the wheel."""
    edges = get_GT_db(name="omnipath")
    assert {"source", "target"}.issubset(edges)
    assert not edges.empty
