namespace Chevie;

// TsChevie ClassicalSymbols.ts, EvenMixedPositions.ts and LocalTraces.ts
// (MIT, see PROVENANCE.md).
/// <summary>A unipotent row for the residual factor at dual +1 in an Sp Jordan series.</summary>
/// <remarks>
/// Use the full catalog order, including the higher-defect symbols. In odd characteristic the two
/// rational components at class eigenvalues ±1 determine the paired local traces.
/// In characteristic two one fixed space carries the entire cuspidal rank.
/// </remarks>
public class SpResidualCharacter
{
    private readonly Rational[] fourier;
    internal SpSymbolFourier Family { get; }

    /// <summary>Rank r of the residual symplectic factor.</summary>
    public int Rank { get; }

    /// <summary>Zero-based row in <see cref="UnipotentValues.Sp(int)"/> for dimension 2r.</summary>
    public int CharacterIndex { get; }

    /// <summary>Normalized row symbol, or the rank-one partition label 11 or 2.</summary>
    public string RowName { get; }

    /// <summary>True when the row belongs to a singleton Fourier family.</summary>
    public bool IsUniform { get; }

    /// <summary>Selects a residual row, retaining its full family Fourier coefficients.</summary>
    /// <param name="rank">Half the dimension of the residual symplectic factor.</param>
    /// <param name="characterIndex">Index in full table order. Rank one has Steinberg first, then the trivial character.</param>
    /// <exception cref="ArgumentOutOfRangeException">The rank is nonpositive or the row is outside the catalog.</exception>
    public SpResidualCharacter(int rank, int characterIndex)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(characterIndex);
        Rank = rank;
        CharacterIndex = characterIndex;
        var symbols = BCCharacters.Symbols(rank, new SignedCharacters());
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(characterIndex, symbols.Length);
        // Rank one uses the partition order 11, 2 in the public catalog.
        var index = rank == 1 ? 1 - characterIndex : characterIndex;
        var symbol = symbols[index];
        RowName = rank == 1 ? BCLabels.RankOne(includeCuspidal: false).Names[characterIndex] : symbol.Name;
        Family = new(symbol.Upper, symbol.Lower);
        fourier = BCCharacters.FourierRow(symbols, index);
        IsUniform = fourier[index] == Rational.One;
    }

    // The Fourier columns occur in defect order, then signed Weyl order.
    // Collect equal relative cycle types before matching them against the class.
    internal IEnumerable<(int[] Cycles, Rational Weight, SpTraceSeries Series)> Expansion(int localLimit)
        => RelativeExpansion(localLimit).Select(t => (t.Pair.SignedLengths(), t.Weight, t.Series));

    internal IEnumerable<(Bipartition Pair, Rational Weight, SpTraceSeries Series)> RelativeExpansion(int localLimit)
    {
        var weyl = new SignedCharacters();
        var offset = 0;
        for (var h = 0; offset < fourier.Length; h++)
        {
            var series = new SpTraceSeries(h);
            if (series.LocalRank > localLimit) yield break;
            var pairs = weyl.Bipartitions(Rank - 2 * series.LocalRank);
            var support = Enumerable.Range(0, pairs.Length).Where(i => !fourier[offset + i].IsZero).ToArray();
            if (support.Length > 0)
            {
                foreach (var pair in pairs)
                {
                    var trace = Rational.Zero;
                    foreach (var i in support)
                        trace += fourier[offset + i] * new Rational(weyl.Character(pairs[i], pair));
                    if (!trace.IsZero)
                        yield return (pair, trace / new Rational(pair.Centralizer()), series);
                }
            }
            offset += pairs.Length;
        }
    }
}
