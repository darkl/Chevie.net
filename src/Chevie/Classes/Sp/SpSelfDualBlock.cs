namespace Chevie;

/// <summary>One ±1 primary space with a specified rational unipotent class in odd characteristic.</summary>
public sealed class SpSelfDualBlock
{
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly BCTableData data;
    internal LaurentPolynomial Centralizer => centralizer.Value;
    internal int Column { get; }
    internal bool CharacteristicTwo => data.CharacteristicTwo;
    internal bool SupportsSeries(int cuspidalRank) => data.RelativeSeries(cuspidalRank).Systems
        .Any(system => system.Support == data.Supports[GeometricClassIndex]);
    internal IReadOnlyList<int> EpsilonZeroParts => data.CharacteristicTwo ? data.EpsilonZeroParts[Column] : [];

    /// <summary>The eigenvalue +1 or −1.</summary>
    public int Root { get; }

    /// <summary>Half the dimension of this primary space.</summary>
    public int Rank { get; }

    /// <summary>The exact rational column name of <see cref="GreenTable.Sp"/>, including its component suffix.</summary>
    public string UnipotentLabel { get; }

    /// <summary>Jordan block sizes at the specified root.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>Zero-based index of the geometric unipotent class in the symplectic factor.</summary>
    public int GeometricClassIndex { get; }

    /// <summary>Zero-based component class in the Springer coordinates of the symplectic factor.</summary>
    public int ComponentRepresentative { get; }

    /// <summary>The label after conjugation by a nonsquare similitude. Sp retains the original label.</summary>
    public string SimilitudePartner { get; }

    /// <summary>Validates a rational column at one root using the Springer data for Sp(2 × rank, q).</summary>
    /// <exception cref="ArgumentOutOfRangeException">The root is outside {+1, −1} or the rank is nonpositive.</exception>
    /// <exception cref="ArgumentNullException">The label is null.</exception>
    /// <exception cref="ArgumentException">The label is absent in this rank.</exception>
    public SpSelfDualBlock(int root, int rank, string unipotentLabel)
        : this(root, Find(root, rank, unipotentLabel)) { }

    private static (BCTableData Data, int Column) Find(int root, int rank, string unipotentLabel, bool characteristicTwo = false)
    {
        if (root is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(root));
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        ArgumentNullException.ThrowIfNull(unipotentLabel);
        var data = new BCTableData(checked(2 * rank), characteristicTwo ? BCFamily.SpCharacteristicTwo : BCFamily.SpOdd);
        var column = Enumerable.Range(0, data.ColumnNames.Count)
            .FirstOrDefault(i => data.ColumnNames[i] == unipotentLabel, -1);
        if (column < 0)
            throw new ArgumentException("Expected a rational Sp column in the specified rank.", nameof(unipotentLabel));
        return (data, column);
    }

    private SpSelfDualBlock(int root, (BCTableData Data, int Column) choice)
    {
        (data, Column) = choice;
        Root = root;
        Rank = data.Rank;
        UnipotentLabel = data.ColumnNames[Column];
        Partition = data.ColumnPartitions[Column];
        (GeometricClassIndex, ComponentRepresentative) = data.Classes[Column];
        SimilitudePartner = data.CharacteristicTwo ? UnipotentLabel : data.SpSimilitudePartner(Column);
        centralizer = new(() => Partition[0] == 1 ? SpJordanClass.GroupOrder(Rank)
            : SpJordanClass.GroupOrder(Rank).DivideExact(data.SingleClassSize(Column)));
    }

    internal static IReadOnlyList<SpSelfDualBlock> Choices(int rank, bool characteristicTwo = false)
    {
        var data = new BCTableData(checked(2 * rank), characteristicTwo ? BCFamily.SpCharacteristicTwo : BCFamily.SpOdd);
        return Array.AsReadOnly(Enumerable.Range(0, data.ColumnNames.Count)
            .Select(column => new SpSelfDualBlock(1, (data, column))).ToArray());
    }

    internal static SpSelfDualBlock InCharacteristicTwo(int rank, string label) =>
        new(1, Find(1, rank, label, characteristicTwo: true));

    internal SpSelfDualBlock AtRoot(int root) => root == Root ? this : new(root, (data, Column));

    internal SpSelfDualBlock SimilitudeConjugate() => new(Root, (data,
        Enumerable.Range(0, data.ColumnNames.Count).First(i => data.ColumnNames[i] == SimilitudePartner)));
}
