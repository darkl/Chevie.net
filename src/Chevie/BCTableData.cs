using System.Numerics;
using static Chevie.BCLabels;
using static Chevie.BCSpringer;

namespace Chevie;

// Common rational classes and Springer factors for types B, C and D.
// See TsChevie ClassicalFamily.ts, ClassicalBCData.ts and TypeDData.ts (MIT, PROVENANCE.md).
internal sealed class BCTableData
{
    private readonly LaurentPolynomial[] sizes;
    private readonly char type;
    internal bool CharacteristicTwo { get; }
    internal int Rank { get; }
    internal bool TwistedD => Series[0].Basis.Kind == SignedBasisKind.TwistedD;
    private Series[] Series { get; }
    internal IReadOnlyList<Support> Supports { get; }
    internal SignedCharacters Weyl { get; } = new();
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    internal IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }
    internal IReadOnlyList<string> ColumnNames { get; }
    internal IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    internal BCTableData(int dimension, BCFamily family = BCFamily.SpOdd)
    {
        type = family switch
        {
            BCFamily.SOOdd or BCFamily.SOCharacteristicTwo => 'B',
            BCFamily.SOPlus or BCFamily.SOPlusCharacteristicTwo or BCFamily.SOMinus => 'D',
            _ => 'C'
        };
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, type switch { 'D' => 4, 'B' => 3, _ => 2 });
        if (type == 'D' && dimension % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "Type D requires an even dimension.");
        if (type == 'B' && dimension % 2 == 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "Type B requires an odd dimension.");
        if (type == 'C' && dimension % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "A symplectic space has even dimension.");

        // At even q, SO(2n+1) acts on its 2n-dimensional symplectic polar quotient.
        // Use the same XSP(4,2) systems as Sp while retaining type B row labels.
        var springerFamily = family == BCFamily.SOCharacteristicTwo ? BCFamily.SpCharacteristicTwo : family;
        CharacteristicTwo = IsCharacteristicTwo(family);
        Rank = dimension / 2;
        (Series, var supports) = Build(Rank, Weyl, springerFamily);
        Supports = supports;
        var classes = supports.SelectMany((s, i) =>
            Enumerable.Range(0, s.Order).Select(j => (Geometric: i, Component: j))).ToArray();
        Classes = Array.AsReadOnly(classes);
        sizes = new LaurentPolynomial[classes.Length];
        // The adjoint rank-one datum has type A₁ labels on both Green and character tables.
        if (type == 'B' && Rank == 1)
            (ColumnNames, ColumnPartitions) = RankOne(includeCuspidal: false);
        else
        {
            ColumnPartitions = Array.AsReadOnly(classes.Select(c => Freeze(supports[c.Geometric].Partition)).ToArray());
            ColumnNames = RationalClassNames(supports, Classes, CharacteristicTwo);
        }
        EpsilonZeroParts = CharacteristicTwo ? Array.AsReadOnly(classes
            .Select(c => Freeze(supports[c.Geometric].EpsilonZeroParts)).ToArray()) : [];
    }

    // Odd-characteristic Sp. The local systems trivial on the center have even
    // codimension. Their common kernel translates the rational component label.
    internal string SpSimilitudePartner(int column)
    {
        return ColumnNames[SimilitudeColumn(column, s => (Rank - s.Rank) % 2 == 0)];
    }

    // Type D series have cuspidal rank 2j² and defect 2j. Defect divisible
    // by four is equivalent to cuspidal rank divisible by eight.
    internal int OrthogonalSimilitudeColumn(int column) =>
        SimilitudeColumn(column, s => (Rank - s.Rank) % 8 == 0);

    private int SimilitudeColumn(int column, Func<Series, bool> descends)
    {
        var (geometric, component) = Classes[column];
        var support = Supports[geometric];
        var masks = Series.Where(descends).SelectMany(s => s.Systems)
            .Where(system => system.Support == support).Select(system => system.Mask).ToArray();
        var kernel = Enumerable.Range(1, support.Order - 1)
            .SingleOrDefault(i => masks.All(mask => BitOperations.PopCount((uint)(mask & i)) % 2 == 0));
        return support.Offset + (component ^ kernel);
    }

    // For a Jordan factor only the series containing the trivial local system
    // contributes to this column's size. Skip the Green basis transform.
    internal LaurentPolynomial SingleClassSize(int column)
    {
        var support = Supports[Classes[column].Geometric];
        var series = Series.Single(s => s.Systems.Any(t => t.Support == support && t.Mask == 0));
        var (_, y) = LocalRows(series.Basis, series.Systems.Select(t => t.Support).ToArray(), green: false);
        ComputeClassSizes(series.Systems, y);
        return sizes[column];
    }

    /// <summary>Return the class sizes after all trivial local systems have contributed.</summary>
    internal IReadOnlyList<LaurentPolynomial> CheckedSizes()
    {
        if (sizes.Any(size => size is null)) throw new ArithmeticException("Missing trivial component character.");
        return Array.AsReadOnly(sizes);
    }

    internal (IReadOnlyList<string> Names, IReadOnlyList<IReadOnlyList<int>> Partitions,
        IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> Bipartitions) GreenRowLabels()
    {
        if (Rank == 1)
        {
            var (names, partitions) = RankOne(includeCuspidal: Series.Length > 1);
            return (names, partitions, []);
        }

        var labels = Series.SelectMany(s => s.Basis.Cycles.Select(p => (s.Rank, p.Pair, p.Constituent))).ToArray();
        string Name(int rank, Bipartition pair, int? constituent)
        {
            var prefix = type == 'D' && rank < Rank ? 'B' : type;
            var name = GreenRowName(prefix, rank, pair);
            if (TwistedD && rank == Rank) return "2" + name;
            return constituent is null ? name : name + "#" + constituent;
        }
        return (Array.AsReadOnly(labels.Select(x => Name(x.Rank, x.Pair, x.Constituent)).ToArray()),
            EmptyPartitions(labels.Length),
            Array.AsReadOnly(labels.Select(x => (Freeze(x.Pair.Positive), Freeze(x.Pair.Negative))).ToArray()));
    }

    internal int?[] RowDegeneracies() =>
        Series.SelectMany(s => s.Basis.Cycles.Select(p => p.Constituent)).ToArray();

    // Keep the signed cycle labels even in rank one. A nonprincipal series
    // omits its square-root shift here so two local factors can share a shift in q.
    internal Series RelativeSeries(int localRank) => Series.Single(s => s.Rank == Rank - localRank);

    internal IEnumerable<(Bipartition Pair, LaurentPolynomial[] Values)> SpGreenRows(int cuspidalRank) =>
        RelativeGreenRows(RelativeSeries(cuspidalRank));

    internal IEnumerable<(Bipartition Pair, LaurentPolynomial[] Values)> RelativeGreenRows(Series block)
    {
        var rows = Expand(block, green: true);
        for (var i = 0; i < rows.Length; i++)
            yield return (block.Basis.Cycles[i].Pair, rows[i]);
    }

    /// <summary>Concatenate Green blocks in Springer order, applying q^((rank − relative rank)/2) in q or √q.</summary>
    internal T[,] GreenValues<T>(Func<LaurentPolynomial, int, T> normalize)
    {
        var values = new T[Classes.Count, Classes.Count];
        var offset = 0;
        foreach (var block in Series)
        {
            var rows = Expand(block, green: true);
            for (var i = 0; i < rows.Length; i++)
                for (var j = 0; j < Classes.Count; j++)
                    values[offset + i, j] = normalize(rows[i][j], Rank - block.Rank);
            offset += rows.Length;
        }
        return values;
    }

    internal static LaurentPolynomial NormalizeInQ(LaurentPolynomial value, int shift)
    {
        if (shift % 2 != 0) throw new ArithmeticException("Expected an integral Springer shift in q.");
        return shift == 0 || value.IsZero ? value : value * LaurentPolynomial.Variable.Pow(shift / 2);
    }

    /// <summary>Apply the family Fourier transform to the almost characters in rational class order.</summary>
    internal (IReadOnlyList<string> Names, IReadOnlyList<IReadOnlyList<int>> Partitions,
        IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> Symbols,
        LaurentPolynomial[][] Values) CharacterRows() =>
        CharacterRows(Rank, Weyl, AlmostCharacters(), CharacteristicTwo);

    // Jordan columns can have a proper initial segment of the odd defects.
    internal static (IReadOnlyList<string> Names, IReadOnlyList<IReadOnlyList<int>> Partitions,
        IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> Symbols,
        LaurentPolynomial[][] Values) CharacterRows(int rank, SignedCharacters weyl,
            LaurentPolynomial[][] almost, bool requireAll = false)
    {
        if (rank == 1)
        {
            // In type A₁ the Steinberg row precedes the trivial row.
            var (names, partitions) = RankOne(includeCuspidal: false);
            return (names, partitions, [], [almost[1], almost[0]]);
        }

        var symbols = BCCharacters.Symbols(rank, weyl);
        if (requireAll && almost.Length != symbols.Length)
            throw new ArithmeticException("The characteristic-two series must cover every symbol.");
        return (Array.AsReadOnly(symbols.Select(s => s.Name).ToArray()), EmptyPartitions(symbols.Length),
            Array.AsReadOnly(symbols.Select(s => (Freeze(s.Upper), Freeze(s.Lower))).ToArray()),
            BCCharacters.Transform(symbols, almost));
    }

    /// <summary>Transform the contributing type D series before translating the low-rank axes.</summary>
    internal (BCCharacters.Symbol[] Symbols, LaurentPolynomial[][] Values) TypeDCharacterRows() =>
        BCCharacters.TypeDRows(Series[0].Basis, Weyl, AlmostCharacters());

    /// <summary>Compute the almost characters in the source order of the family Fourier transform.</summary>
    private LaurentPolynomial[][] AlmostCharacters()
    {
        // In odd characteristic only the principal Springer series contributes.
        if (!CharacteristicTwo) return Expand(Series[0], green: false);

        // XSP(4,2) sends signed defect d to symbol defect |2d-1|.
        // In split type D, XSP(4,0) sends even defect d to symbol defect 2d.
        // Both enumerate the relative characters in symbol order, so concatenate
        // the series after applying each integral cuspidal shift.
        var result = new List<LaurentPolynomial[]>(Classes.Count);
        foreach (var block in Series)
        {
            var rows = Expand(block, green: false);
            var shift = Rank - block.Rank;
            if (shift != 0)
                foreach (var row in rows)
                    for (var j = 0; j < row.Length; j++)
                        row[j] = NormalizeInQ(row[j], shift);
            result.AddRange(rows);
        }
        return result.ToArray();
    }

    /// <summary>Factor one Springer series before expanding its component characters.</summary>
    internal (LaurentPolynomial[,] Rows, LaurentPolynomial[,] Y) LocalRows(
        SignedBasis basis, Support[] supports, bool green)
    {
        var shift = Rank - basis.Rank;
        var positiveRoots = checked(Rank * (type == 'D' ? Rank - 1 : Rank));
        var (characters, pairing) = Weyl.Pairing(basis, positiveRoots - shift);
        var (x, y) = GreenKernel.Factor(pairing, supports.Select(s => s.Dimension).ToArray(),
            supports.Select(s => s.Offset).ToArray());
        return (green ? GreenKernel.Transform(characters, x) : x, y);
    }

    // The Green basis uses the relative Weyl transform. Almost characters
    // use X directly. Expand both in the same rational class order.
    private LaurentPolynomial[][] Expand(Series block, bool green)
    {
        var systems = block.Systems;
        var (source, y) = LocalRows(block.Basis, systems.Select(s => s.Support).ToArray(), green);
        var rows = new LaurentPolynomial[systems.Length][];

        // Component characters expand local systems into rational classes.
        for (var i = 0; i < systems.Length; i++)
        {
            var row = Enumerable.Repeat(LaurentPolynomial.Zero, sizes.Length).ToArray();
            for (var k = 0; k < systems.Length; k++)
            {
                var (support, mask) = systems[k];
                AddComponents(row.AsSpan(support.Offset, support.Order), mask, source[i, k]);
            }
            rows[i] = row;
        }

        ComputeClassSizes(systems, y);
        return rows;
    }

    // The component character table is symmetric, with inverse equal to
    // the same table divided by the group order. Only the trivial local
    // system's row of Y gives sizes, and only on its own support.
    private void ComputeClassSizes(LocalSystem[] systems, LaurentPolynomial[,] y)
    {
        for (var i = 0; i < systems.Length; i++)
        {
            var (support, mask) = systems[i];
            if (mask != 0) continue;
            var block = sizes.AsSpan(support.Offset, support.Order);
            block.Fill(LaurentPolynomial.Zero);
            var scale = new Rational(1, support.Order);
            for (var k = 0; k < systems.Length; k++)
                if (systems[k].Support == support)
                    AddComponents(block, systems[k].Mask, scale * y[i, k]);
        }
    }

    /// <summary>Add a local system's coefficient times its binary character to one support's rational columns.</summary>
    private static void AddComponents(Span<LaurentPolynomial> block, int mask, LaurentPolynomial coefficient)
    {
        if (coefficient.IsZero) return;
        for (var j = 0; j < block.Length; j++)
        {
            var negative = BitOperations.PopCount((uint)(mask & j)) % 2 != 0;
            block[j] += negative ? -coefficient : coefficient;
        }
    }
}
