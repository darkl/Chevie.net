namespace Chevie;

/// <summary>A fixed dual factor in graph-orbit order, before choosing a relative frame.</summary>
public sealed class SpinFixedSymbol
{
    private readonly Lazy<LaurentPolynomial> degree;

    /// <summary>Canonical ordered beta sets, including the empty fixed space.</summary>
    public ReciprocalSymbol Symbol { get; }
    /// <summary>Rank over the field of definition of the factor.</summary>
    public int Rank => Symbol.Rank;
    /// <summary>Native zero-based unipotent index, absent at rank zero.</summary>
    public int? CharacterIndex => Rank == 0 ? null : Symbol.Index;
    /// <summary>−1 for a nonsplit even orthogonal factor, +1 otherwise.</summary>
    public int WittSign { get; }
    /// <summary>True for equal beta sets, including the empty type D symbol.</summary>
    public bool IsDegenerate => Symbol.Upper.SequenceEqual(Symbol.Lower);

    internal SpinFixedSymbol(ReciprocalSymbol symbol, bool even)
    {
        Symbol = symbol;
        WittSign = even && (symbol.Upper.Count - symbol.Lower.Count) % 4 != 0 ? -1 : 1;
        degree = new(() => even ? new SOEvenFixedCharacter(Rank, WittSign, Symbol.Index).Degree
            : JordanDegree.SymplecticResidual(Symbol));
    }

    internal (LaurentPolynomial Order, LaurentPolynomial Degree) Factor(bool even, bool quadratic)
    {
        var order = OrthogonalBlockChoice.FactorOrder(Rank, even ? WittSign : null);
        if (!quadratic) return (order, degree.Value);
        var square = LaurentPolynomial.Variable.Pow(2);
        return (order.Substitute(square), degree.Value.Substitute(square));
    }
}

// Spectra.ts (MIT, PROVENANCE.md). Simultaneous negation compares fixed
// factors first, then the decorated free pairs. It acts on the end frame too.
internal sealed class SpinSpectra(SpinCharacterCatalog catalog)
{
    private readonly bool even = catalog.Dimension % 2 == 0;
    private readonly Dictionary<int, SpinFixedSymbol[]> labels = [];
    private readonly SymmetricCharacters symmetric = new();

    private SpinFixedSymbol[] Labels(int rank)
    {
        if (labels.TryGetValue(rank, out var group)) return group;
        IEnumerable<ReciprocalSymbol> symbols = !even ? ReciprocalSymbols.Connected(rank)
            : rank == 0 ? [new(0, 0, [], [])] : ReciprocalSymbols.Orthogonal(rank);
        return labels[rank] = symbols.Select(s => new SpinFixedSymbol(s, even)).ToArray();
    }

    private IEnumerable<(SpinFixedSymbol First, SpinFixedSymbol? Second, int Order)> Choices(int cover, int rank)
    {
        if (cover == -1)
        {
            // The two roots are exchanged. One label over q² uses twice its rank.
            if (rank % 2 == 0)
                foreach (var symbol in Labels(rank / 2)) yield return (symbol, null, 0);
            yield break;
        }
        for (var r = rank; 2 * r >= rank; r--)
        {
            var left = Labels(r);
            var right = Labels(rank - r);
            for (var i = 0; i < left.Length; i++)
            for (var j = 0; j < right.Length; j++)
            {
                var order = 2 * r == rank ? i - j : 2 * r - rank;
                if (order >= 0) yield return (left[i], right[j], order);
            }
        }
    }

    internal IEnumerable<SpinSpectrum> Enumerate()
    {
        var rank = catalog.Dimension / 2;
        int[] covers = catalog.Image is SpinImage.Omega or SpinImage.ProjectiveOmega ? [1] : [1, -1];
        foreach (var cover in covers)
        for (var fixedRank = 0; fixedRank <= rank; fixedRank++)
        {
            var profiles = SpinOrbitCatalog.Dual(rank - fixedRank, catalog.QMod8, cover);
            var oppositeSign = profiles.MinusOneSign * cover;
            foreach (var (first, second, comparison) in Choices(cover, fixedRank))
            foreach (var orbits in profiles.Families)
            {
                var order = comparison == 0 ? orbits.SideComparison : comparison;
                if (order < 0) continue;
                var a = orbits.OppositeSize;
                if (even)
                {
                    var witt = first.WittSign * (second?.WittSign ?? 1) * (a % 2 == 0 ? 1 : oppositeSign);
                    foreach (var c in orbits.Coordinates)
                        if ((c.First.Sum() + c.Second.Sum()) % 2 != 0) witt *= c.Pool.Sign;
                    if (witt != catalog.WittSign) continue;
                }

                var degenerate = first.IsDegenerate && second?.IsDegenerate == true;
                var disconnected = even && !first.IsDegenerate && second?.IsDegenerate != true;
                var paired = order == 0;
                if (even && cover == -1) paired &= first.WittSign == (a % 2 == 0 ? 1 : -1);
                else if (degenerate) paired &= a % 2 == 0;

                // A paired square-multiplier graph packet already contains both forks.
                var framed = even && (cover == -1 || (degenerate && !(paired && first.Rank > 0)));
                foreach (var exceptional in symmetric.Partitions(a))
                {
                    var shape = new SpinSpectrumShape(catalog, first, second, paired, disconnected,
                        orbits, oppositeSign, exceptional);
                    var positive = new SpinSpectrum(shape, framed ? 1 : null);
                    if (positive.Allowed) yield return positive;
                    if (framed && (order != 0 || paired))
                    {
                        var negative = new SpinSpectrum(shape, -1);
                        if (negative.Allowed) yield return negative;
                    }
                }
            }
        }
    }
}
