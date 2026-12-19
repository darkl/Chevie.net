namespace Chevie;

// TsChevie ClassicalSymbols.ts, EvenMixedPositions.ts and LocalTraces.ts
// (MIT, see PROVENANCE.md).
/// <summary>A unipotent row for the residual factor at dual +1 in an odd-characteristic Sp series.</summary>
/// <remarks>
/// Use the full catalog order, including the higher-defect symbols. The two
/// rational components at class eigenvalues ±1 determine the paired local traces.
/// </remarks>
public class SpResidualCharacter
{
    private readonly Rational[] fourier;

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
        if (rank == 1)
        {
            var names = BCLabels.RankOne(includeCuspidal: false).Names;
            ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(characterIndex, names.Count);
            RowName = names[characterIndex];
            IsUniform = true;
            fourier = new Rational[2];
            fourier[1 - characterIndex] = Rational.One;
            return;
        }

        var symbols = BCCharacters.Symbols(rank, new SignedCharacters());
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(characterIndex, symbols.Length);
        RowName = symbols[characterIndex].Name;
        fourier = BCCharacters.FourierRow(symbols, characterIndex);
        IsUniform = fourier[characterIndex] == Rational.One;
    }

    // The Fourier columns occur in defect order, then signed Weyl order.
    // Collect equal relative cycle types before matching them against the class.
    internal IEnumerable<(int[] Cycles, Rational Weight, SpTraceSeries Series)> Expansion(int localLimit)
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
                        yield return (pair.SignedLengths(), trace / new Rational(pair.Centralizer()), series);
                }
            }
            offset += pairs.Length;
        }
    }
}
