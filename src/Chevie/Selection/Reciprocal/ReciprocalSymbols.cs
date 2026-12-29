namespace Chevie;

/// <summary>An ordered symbol on a fixed space in the dual group.</summary>
public sealed class ReciprocalSymbol
{
    /// <summary>Rank of the fixed factor.</summary>
    public int Rank { get; }
    /// <summary>First increasing beta set.</summary>
    public IReadOnlyList<int> Upper { get; }
    /// <summary>Second increasing beta set.</summary>
    public IReadOnlyList<int> Lower { get; }

    internal int Index { get; }
    internal string Label { get; }

    internal ReciprocalSymbol(int rank, int index, int[] upper, int[] lower)
    {
        Rank = rank;
        Index = index;
        Upper = Array.AsReadOnly(upper);
        Lower = Array.AsReadOnly(lower);
        Label = $"({PartitionLabels.Cycles(upper)} | {PartitionLabels.Cycles(lower)})";
    }
}

/// <summary>Dual Jordan parameter with signed GL/U factors and ordered fixed symbols.</summary>
public sealed class ReciprocalCharacterFamily : ReciprocalFamily
{
    /// <summary>Dual +1 symbol, including the rank-zero symbol.</summary>
    public ReciprocalSymbol Positive { get; }
    /// <summary>Dual −1 symbol when present. For Sp the row order specifies the extension.</summary>
    public ReciprocalSymbol? Negative { get; }

    internal ReciprocalCharacterFamily(string id, string label, ReciprocalProfile profile,
        ReciprocalSymbol positive, ReciprocalSymbol? negative) : base(id, label, profile) =>
        (Positive, Negative) = (positive, negative);
}

internal sealed record ReciprocalRow(ReciprocalProfile Profile, ReciprocalSymbol Positive, ReciprocalSymbol? Negative);

// TsChevie reciprocalRows, fixedLabels and markedSymbol (MIT, see PROVENANCE.md).
internal static class ReciprocalSymbols
{
    internal static IEnumerable<ReciprocalCharacterFamily> Rows(int rank, bool symplectic, Func<int, string, string> id)
    {
        var index = 0;
        foreach (var row in Profiles(rank, symplectic))
        {
            var label = row.Positive.Label;
            if (row.Negative != null) label += " −1 " + row.Negative.Label;
            if (row.Profile.Shape.Length != 0) label += " " + row.Profile.Shape;
            yield return new(id(index++, label), label, row.Profile, row.Positive, row.Negative);
        }
    }

    internal static IEnumerable<ReciprocalRow> Profiles(int rank, bool symplectic, bool restoreNegativeOrder = true, bool characteristicTwo = false)
    {
        var cache = new Dictionary<(int Rank, bool Even), ReciprocalSymbol[]>();
        for (var fixedRank = 0; fixedRank <= rank; fixedRank++)
        foreach (var profile in ReciprocalProfile.Enumerate(rank - fixedRank, 'k', characteristicTwo))
        for (var b = 0; b <= (characteristicTwo ? 0 : fixedRank); b++)
        foreach (var negative in b == 0 ? new ReciprocalSymbol?[] { null } : Fixed(b, symplectic))
        foreach (var positive in Fixed(fixedRank - b, false))
        {
            yield return new(profile, positive, negative);
            // Sp retains both ordered constituents. GSp retains the one graph orbit.
            if (restoreNegativeOrder && symplectic && negative != null && !negative.Upper.SequenceEqual(negative.Lower))
                yield return new(profile, positive, new(b, negative.Index, negative.Lower.ToArray(), negative.Upper.ToArray()));
        }

        ReciprocalSymbol[] Fixed(int r, bool even)
        {
            if (!cache.TryGetValue((r, even), out var symbols))
                cache[(r, even)] = symbols = even ? Orthogonal(r).ToArray() : Connected(r);
            return symbols;
        }
    }

    internal static ReciprocalSymbol[] Connected(int rank)
    {
        var symbols = BCCharacters.Symbols(rank, new SignedCharacters());
        if (rank == 1) Array.Reverse(symbols); // A₁ uses the partition order 11, 2.
        return symbols.Select((s, i) => new ReciprocalSymbol(rank, i, s.Upper, s.Lower)).ToArray();
    }

    internal static IEnumerable<ReciprocalSymbol> Orthogonal(int rank)
    {
        if (rank == 1)
        {
            yield return new(1, 0, [1], [0]);
            yield return new(1, 0, [0, 1], []);
            yield break;
        }

        var weyl = new SignedCharacters();
        foreach (var twisted in new[] { false, true })
        {
            var basis = SignedBasis.Create(rank, weyl.Bipartitions(rank),
                twisted ? SignedBasisKind.TwistedD : SignedBasisKind.SplitD);
            var symbols = BCCharacters.TypeDSymbols(basis, weyl).Symbols;
            var order = rank < 4 ? EvenOrthogonalUnipotentValues.LowRankOrder(rank, twisted)
                : Enumerable.Range(0, symbols.Length).ToArray();
            var seen = new HashSet<string>();
            for (var i = 0; i < order.Length; i++)
            {
                var (a, b, _) = symbols[order[i]];
                // Put the longer row first, breaking ties at the largest differing entry.
                var comparison = a.Length.CompareTo(b.Length);
                for (var j = a.Length - 1; comparison == 0 && j >= 0; j--)
                    comparison = a[j].CompareTo(b[j]);
                if (comparison < 0) (a, b) = (b, a);
                var symbol = new ReciprocalSymbol(rank, i, a, b);
                if (seen.Add(symbol.Label)) yield return symbol; // one orbit of the fork pair
            }
        }
    }
}
