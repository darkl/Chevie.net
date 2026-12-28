namespace Chevie;

/// <summary>The unipotent decoration on the unique self-dual eigenspace of Sp in characteristic two.</summary>
/// <remarks>Labels come from GreenTable.SpCharacteristicTwo. Parenthesized paired blocks
/// mark epsilon zero; a suffix on the whole partition distinguishes rational components.</remarks>
public sealed class SpCharacteristicTwoBlock
{
    internal SpSelfDualBlock Basis { get; }
    internal LaurentPolynomial Centralizer => Basis.Centralizer;
    /// <summary>Half the dimension of the unique fixed eigenspace.</summary>
    public int Rank => Basis.Rank;
    /// <summary>Exact characteristic-two rational column label.</summary>
    public string UnipotentLabel => Basis.UnipotentLabel;
    /// <summary>Jordan block sizes, in nonincreasing order.</summary>
    public IReadOnlyList<int> Partition => Basis.Partition;
    /// <summary>Even block sizes marked epsilon zero, one entry per marked pair.</summary>
    public IReadOnlyList<int> EpsilonZeroParts => Basis.EpsilonZeroParts;
    /// <summary>Zero-based geometric class in the characteristic-two Springer ordering.</summary>
    public int GeometricClassIndex => Basis.GeometricClassIndex;
    /// <summary>Zero-based rational component within that geometric support.</summary>
    public int ComponentRepresentative => Basis.ComponentRepresentative;
    /// <summary>The same rational label: similitude fusion is trivial in characteristic two.</summary>
    public string SimilitudePartner => UnipotentLabel;

    /// <summary>Validates one exact rational label in the characteristic-two Sp factor of rank n.</summary>
    /// <param name="rank">Positive half-dimension n.</param>
    /// <param name="unipotentLabel">A label from GreenTable.SpCharacteristicTwo(2 * rank).</param>
    /// <exception cref="ArgumentException">The label belongs to another rank or characteristic.</exception>
    public SpCharacteristicTwoBlock(int rank, string unipotentLabel) =>
        Basis = SpSelfDualBlock.InCharacteristicTwo(rank, unipotentLabel);

    private SpCharacteristicTwoBlock(SpSelfDualBlock basis) => Basis = basis;
    internal static IReadOnlyList<SpCharacteristicTwoBlock> Choices(int rank) =>
        Array.AsReadOnly(SpSelfDualBlock.Choices(rank, characteristicTwo: true)
            .Select(b => new SpCharacteristicTwoBlock(b)).ToArray());
}
