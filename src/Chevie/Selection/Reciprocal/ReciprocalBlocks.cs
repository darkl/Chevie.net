namespace Chevie;

/// <summary>Rational unipotent data on a fixed eigenspace of a class representative.</summary>
public sealed class ReciprocalBlock
{
    /// <summary>Eigenvalue +1 or −1.</summary>
    public int Sign { get; }
    /// <summary>Half the dimension rounded down, including rank zero for a line.</summary>
    public int Rank { get; }
    /// <summary>First connected class label in native order.</summary>
    public string Label => Labels[0];
    /// <summary>Connected labels, including both orientations of a fused very-even pair.</summary>
    public IReadOnlyList<string> Labels { get; }
    /// <summary>Discriminant sign on the odd orthogonal +1 space, otherwise null.</summary>
    public int? DiscriminantSign { get; }
    /// <summary>+1 for a split and −1 for a nonsplit even orthogonal space, otherwise null.</summary>
    public int? WittSign { get; }

    internal ReciprocalBlock(int sign, int rank, IReadOnlyList<string> labels,
        int? discriminantSign = null, int? wittSign = null) =>
        (Sign, Rank, Labels, DiscriminantSign, WittSign) = (sign, rank, labels, discriminantSign, wittSign);
}

/// <summary>A rational Jordan family with fixed blocks in eigenvalue order +1, −1.</summary>
public sealed class ReciprocalClassFamily : ReciprocalFamily
{
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly Lazy<SpJordanClass>? jordan;

    /// <summary>Nonempty fixed spaces, including the compulsory +1 space in odd SO.</summary>
    public IReadOnlyList<ReciprocalBlock> Blocks { get; }
    /// <summary>Full rational centralizer order of one class representative.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;

    /// <summary>Formal summands of each trace x + x⁻¹ in class input order.</summary>
    /// <remarks>The sum is unchanged when the chosen root is inverted.</remarks>
    public IEnumerable<(SpDeterminantPower Element, SpDeterminantPower Reciprocal)> TracePairs
    {
        get
        {
            foreach (var orbit in Orbits)
            {
                var x = new SpDeterminantPower(orbit.Name, orbit.FieldDegree, 0, null, null, null, false, 1);
                yield return (x, x with { Exponent = -1 });
            }
        }
    }

    internal SpJordanClass SymplecticClass => jordan!.Value;

    internal ReciprocalClassFamily(string id, string label, ReciprocalProfile profile, int rank,
        ReciprocalBlock[] blocks, Func<LaurentPolynomial>? orthogonal = null) : base(id, label, profile)
    {
        Blocks = Array.AsReadOnly(blocks);
        if (orthogonal == null)
        {
            jordan = new(() => new SpJordanClass(checked(2 * rank), profile.Primary,
                blocks.Select(b => new SpSelfDualBlock(b.Sign, b.Rank, b.Label)).ToArray()));
            centralizer = new(() => jordan.Value.CentralizerOrder);
        }
        else centralizer = new(orthogonal);
    }
}

// SymplecticClassCatalog.ts and OddOrthogonalJordanCatalog.ts order the fixed spaces differently.
internal static class ReciprocalBlocks
{
    internal static IEnumerable<ReciprocalClassFamily> Columns(int rank, bool symplectic, Func<int, string, string> id) =>
        symplectic ? Symplectic(rank, id) : OddOrthogonal(rank, id);

    private static IEnumerable<ReciprocalClassFamily> Symplectic(int rank, Func<int, string, string> id)
    {
        var labels = new Dictionary<int, IReadOnlyList<string>>();
        var index = 0;
        for (var i = 0; i <= rank; i++)
        for (var j = 0; j <= rank - i; j++)
        foreach (var plus in Choices(i, 1))
        foreach (var minus in Choices(j, -1))
        foreach (var profile in ReciprocalProfile.Enumerate(rank - i - j, 'x'))
        {
            var blocks = new[] { plus, minus }.OfType<ReciprocalBlock>().ToArray();
            var label = string.Join(" ", blocks.Select(b => (b.Sign == 1 ? "plus " : "minus ") + b.Label)
                .Append(profile.Shape).Where(s => s.Length != 0));
            yield return new(id(index++, label), label, profile, rank, blocks);
        }

        IEnumerable<ReciprocalBlock?> Choices(int r, int sign)
        {
            if (r == 0) return [null];
            if (!labels.TryGetValue(r, out var names))
                labels[r] = names = new BCTableData(checked(2 * r)).ColumnNames;
            return names.Select(name => new ReciprocalBlock(sign, r, Array.AsReadOnly(new[] { name })));
        }
    }

    private static IEnumerable<ReciprocalClassFamily> OddOrthogonal(int rank, Func<int, string, string> id)
    {
        var even = new Dictionary<int, OrthogonalBlockChoice[]>();
        var index = 0;
        for (var i = 0; i <= rank; i++)
        foreach (var plus in OrthogonalBlockChoice.Enumerate(i, null))
        for (var j = 0; j <= rank - i; j++)
        foreach (var minus in Choices(j))
        foreach (var profile in ReciprocalProfile.Enumerate(rank - i - j, 'x'))
        {
            var discriminant = minus?.WittSign ?? 1;
            foreach (var p in profile.Primary)
                if (p.Sign < 0 && p.Multiplicity % 2 != 0) discriminant *= -1;
            var blocks = new List<ReciprocalBlock> { new(1, i, plus.Labels, discriminant) };
            var label = "+ " + plus.Labels[0];
            if (minus != null)
            {
                blocks.Add(new(-1, j, minus.Labels, wittSign: minus.WittSign));
                label += (minus.WittSign == 1 ? " − split " : " − nonsplit ") + minus.Labels[0];
            }
            if (profile.Shape.Length != 0) label += " " + profile.Shape;
            yield return new(id(index++, label), label, profile, rank, blocks.ToArray(),
                () => Centralizer(plus, minus, profile.Primary));
        }

        IEnumerable<OrthogonalBlockChoice?> Choices(int r)
        {
            if (r == 0) return [null];
            if (!even.TryGetValue(r, out var choices))
                even[r] = choices = OrthogonalBlockChoice.Enumerate(r, 1)
                    .Concat(OrthogonalBlockChoice.Enumerate(r, -1)).ToArray();
            return choices;
        }
    }

    private static LaurentPolynomial Centralizer(OrthogonalBlockChoice plus, OrthogonalBlockChoice? minus,
        SpPrimary[] primary)
    {
        var order = plus.Centralizer.Value;
        // A determinant-reversing isometry stabilizes the even block precisely
        // when its connected class is fixed by the natural graph action.
        if (minus != null) order *= minus.Centralizer.Value * (minus.Labels.Count == 1 ? 2 : 1);
        foreach (var p in primary)
            order *= TypeAJordanData.PrimaryCentralizer(p.Partition, p.Degree, p.Sign == -1);
        return order;
    }
}
