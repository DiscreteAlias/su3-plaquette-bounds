"""Optional search for fresh prices on the frozen model. Requires SciPy 1.17.0."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_checks import build, verify, dual


def fit(keys, eq, rows):
    import numpy as np
    from scipy.optimize._highspy._core import _Highs as Highs, HighsStatus

    def solver():
        h = Highs()
        opts = dict(solver="ipm", presolve="off", run_crossover="off", threads=1,
                    ipm_iteration_limit=160, ipm_optimality_tolerance=8e-9,
                    small_matrix_value=1.001e-12)
        for name, value in opts.items():
            assert h.setOptionValue(name, value) == HighsStatus.kOk
        return h

    # Scaling affects the search only. Eliminate the normalization row
    # when exporting prices. Both exact checks work on homogeneous rows.
    scale = 3000
    h = solver()
    h.setOptionValue("presolve", "on")
    n = len(keys)
    c = np.zeros(n)
    c[keys["y",]] = scale
    h.addCols(n, c, np.zeros(n), np.full(n, np.inf), 0, [], [], [])
    matrix = eq + [{keys["old", "one"]: 1}] + rows
    starts = np.cumsum([0] + [len(row) for row in matrix])
    factors = [max(map(abs, row.values())) for row in matrix]
    indices = [j for row in matrix for j in row]
    values = [a/m for row, m in zip(matrix, factors, strict=True) for a in row.values()]
    lower = np.zeros(len(matrix))
    lower[len(eq)] = scale
    upper = lower.copy()
    upper[len(eq)+1:] = np.inf
    h.addRows(len(matrix), lower, upper, len(indices), starts[:-1], indices, values)
    del indices, values
    h.presolve()
    reduced = solver()
    reduced.passModel(h.getPresolvedLp())
    reduced.run()
    print("Search status", reduced.getModelStatus())
    h.postsolve(reduced.getSolution())
    prices = np.array(h.getSolution().row_dual) / scale
    assert len(prices) == len(matrix) and np.isfinite(prices).all()
    return dual.integer_prices(prices, len(eq))


def main():
    if len(sys.argv) != 2:
        raise SystemExit("Specify a new output ZIP filename")
    output = Path(sys.argv[1])
    if output.exists():
        raise SystemExit("Choose an unused filename")
    program = build()
    prices = fit(*program[:3])
    verify(program, prices, dual.THRESHOLD)
    dual.save(output, prices, program[-1])
    assert dual.read(output, program[-1]) == prices
    print("Verified a fresh certificate at", output)


if __name__ == "__main__":
    main()
