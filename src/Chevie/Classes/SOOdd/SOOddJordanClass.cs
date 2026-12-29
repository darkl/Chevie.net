namespace Chevie;

/// <summary>A rational unipotent class on a fixed eigenspace of an odd-dimensional SO class.</summary>
public sealed class SOOddSelfDualBlock
{
    internal OrthogonalBlockChoice Choice { get; }

    /// <summary>Eigenvalue +1 or −1.</summary>
    public int Root { get; }
    /// <summary>Half the dimension rounded down. The positive space may be a line.</summary>
    public int Rank => Choice.Rank;
    /// <summary>+1 for a split and −1 for a nonsplit negative space, otherwise null.</summary>
    public int? WittSign => Choice.WittSign;
    /// <summary>First native connected label in the selected rational orbit.</summary>
    public string UnipotentLabel => Choice.Labels[0];
    /// <summary>All connected labels, retaining both orientations of a fused very-even class.</summary>
    public IReadOnlyList<string> Labels => Choice.Labels;
    /// <summary>Jordan partition in the vector representation.</summary>
    public IReadOnlyList<int> Partition { get; }
    /// <summary>Centralizer order in the connected orthogonal factor.</summary>
    public LaurentPolynomial ConnectedCentralizerOrder => Choice.Centralizer.Value;

    /// <summary>Selects a rational label in the specified fixed space.</summary>
    /// <param name="root">+1 for an odd space or −1 for an even space.</param>
    /// <param name="rank">Rank of the fixed space. A negative space has positive rank.</param>
    /// <param name="unipotentLabel">Native label, with 1 for the positive line and 11 for a negative plane.</param>
    /// <param name="wittSign">Required only at −1, where +1 means split and −1 means nonsplit.</param>
    /// <exception cref="ArgumentException">The label, rank, root or form is incompatible.</exception>
    public SOOddSelfDualBlock(int root, int rank, string unipotentLabel, int? wittSign = null)
        : this(root, Select(root, rank, unipotentLabel, wittSign)) { }

    internal SOOddSelfDualBlock(int root, OrthogonalBlockChoice choice)
    {
        Choice = choice;
        Root = root;
        Partition = Array.AsReadOnly(Choice.Partition);
    }

    private static OrthogonalBlockChoice Select(int root, int rank, string unipotentLabel, int? wittSign)
    {
        ArgumentNullException.ThrowIfNull(unipotentLabel);
        if (root is not (1 or -1) || rank < (root == 1 ? 0 : 1) ||
            (root == 1 ? wittSign != null : wittSign is not (1 or -1)))
            throw new ArgumentException("Specify an odd positive space or a positive-rank even negative space with its Witt sign.");
        return OrthogonalBlockChoice.Enumerate(rank, wittSign)
            .FirstOrDefault(c => c.Labels.Contains(unipotentLabel))
            ?? throw new ArgumentException("Unknown rational label in the specified fixed space.", nameof(unipotentLabel));
    }
}

/// <summary>An immutable supplied Jordan class for SO(2n + 1, q) in odd characteristic.</summary>
/// <remarks>Free eigenvalues specify disjoint full reciprocal orbits. The rational fixed labels
/// retain the Witt form at −1. The discriminant at +1 is determined by the full profile.</remarks>
public sealed class SOOddJordanClass
{
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly ReciprocalSupply supply;

    /// <summary>Odd vector dimension 2n + 1, at least three.</summary>
    public int Dimension { get; }
    /// <summary>Sorted free primary factors with the names x1, x2, …</summary>
    public IReadOnlyList<(string Orbit, SpPrimary Block)> Primary { get; }
    /// <summary>The compulsory odd +1 space.</summary>
    public SOOddSelfDualBlock Positive { get; }
    /// <summary>The even −1 space, when present.</summary>
    public SOOddSelfDualBlock? Negative { get; }
    /// <summary>Discriminant sign on the +1 space in the split ambient vector form.</summary>
    public int PositiveDiscriminantSign { get; }
    /// <summary>Required and available distinct trace orbits by degree and sign.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => supply.Capacities;
    /// <summary>Number of rational classes of this shape as a polynomial in q.</summary>
    public LaurentPolynomial ClassMultiplicity => supply.Multiplicity.Value;
    /// <summary>Full centralizer order, including the rational component stabilizer.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one rational conjugacy class.</summary>
    public LaurentPolynomial ClassSize => SpJordanClass.GroupOrder(Dimension / 2).DivideExact(CentralizerOrder);

    /// <summary>Copies, sorts and validates a complete marked Jordan profile.</summary>
    /// <exception cref="ArgumentException">The fixed roots or total dimension are incompatible.</exception>
    public SOOddJordanClass(int dimension, SpPrimary[] primary, SOOddSelfDualBlock positive,
        SOOddSelfDualBlock? negative = null)
        : this(dimension, primary, positive, negative, preserveOrder: false) { }

    // Spin restrictions retain the supplied order of the signed cycles.
    internal SOOddJordanClass(int dimension, SpPrimary[] primary, SOOddSelfDualBlock positive,
        SOOddSelfDualBlock? negative, bool preserveOrder)
    {
        ArgumentNullException.ThrowIfNull(primary);
        ArgumentNullException.ThrowIfNull(positive);
        if (dimension < 3 || dimension % 2 != 1) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (positive.Root != 1 || negative?.Root == 1)
            throw new ArgumentException("The fixed spaces must occur in eigenvalue order +1, −1.");
        long rank = positive.Rank + (long)(negative?.Rank ?? 0);
        foreach (var p in primary)
        {
            ArgumentNullException.ThrowIfNull(p, nameof(primary));
            rank = checked(rank + (long)p.Degree * p.Multiplicity);
        }
        if (rank != dimension / 2) throw new ArgumentException("The primary spaces must fill the vector dimension.");
        Dimension = dimension;
        Positive = positive;
        Negative = negative;
        var blocks = preserveOrder ? primary.ToArray() :
            primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        Primary = Array.AsReadOnly(blocks.Select((p, i) => (OrdinaryCharacterSelector.Name('x', i), p)).ToArray());
        var discriminant = negative?.WittSign ?? 1;
        foreach (var p in blocks)
            if (p.Sign == -1 && p.Multiplicity % 2 != 0) discriminant *= -1;
        PositiveDiscriminantSign = discriminant;
        supply = new(blocks);
        centralizer = new(() => OrthogonalBlockChoice.JordanCentralizer(positive.Choice, negative?.Choice, blocks));
    }
}
