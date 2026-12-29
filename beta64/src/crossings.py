"""Point-specific lower supports for retaining one crossing representation."""
from fractions import Fraction as F
from coef19 import B

# Entries are (input, retained output, offset, lower coefficient).
# Keep this order fixed because the serialized plans index the rows.
PARAMETERS = (
    (1, 3, "0"), (2, 5, "0"),
    (1, 2, ".055"), (1, 2, ".06"), (1, 2, ".075"),
    (2, 0, ".01"), (2, 0, ".015"), (2, 0, ".02"), (2, 0, ".025"),
    (2, 0, ".03"), (2, 0, ".04"), (2, 0, ".05"), (2, 0, ".06"), (2, 0, ".07"),
)
COEFFICIENTS = {
    F(32, 5): (
        ".3072814", ".4846699", ".22665", ".2308314", ".2431014",
        ".0351841", ".0445124", ".0523930", ".0593900", ".0656777",
        ".0768938", ".0867726", ".0958945", ".1040719",
    ),
    F(6): (
        ".2719234", ".4326927", ".2043912", ".2082213", ".2187030",
        ".0326645", ".0411645", ".0483494", ".0546419", ".0604195",
        ".0704732", ".0790125", ".0869878", ".0939324",
    ),
}
LOW = [(*p, a) for p, a in zip(PARAMETERS, COEFFICIENTS[B], strict=True)]
SEXTET, OCTET, ANTI, SINGLET = (F(LOW[i][-1]) for i in (0, 1, 3, 11))
