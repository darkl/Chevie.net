using System.Numerics;

namespace Chevie;

/// <summary>A lazy arbitrary-rank Jordan class catalog for Sp(2n,q) over characteristic-two fields.</summary>
/// <remarks>Metadata retain the native primary order and every epsilon/rational mark.
/// Requesting a prefix constructs no ordinary character expansion or Green value table.</remarks>
public sealed class SpCharacteristicTwoClassCatalog
{
    private readonly Dictionary<int, IReadOnlyList<SpCharacteristicTwoBlock>> blocks = [];
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Positive even vector dimension 2n.</summary>
    public int Dimension { get; }
    /// <summary>Symplectic rank n.</summary>
    public int Rank => Dimension / 2;
    /// <summary>Order q^(n²)·product(q^(2i)−1).</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Reiterable native class profiles, including shapes unavailable at small fields.</summary>
    public IEnumerable<SpCharacteristicTwoJordanClass> ClassTypes => Enumerate();

    /// <summary>Creates a symbolic catalog without choosing a field or evaluating class functions.</summary>
    /// <param name="dimension">Positive even defining dimension 2n.</param>
    public SpCharacteristicTwoClassCatalog(int dimension)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        Dimension = dimension;
        order = new(() => SpJordanClass.GroupOrder(Rank));
    }

    /// <summary>Normalizes one supplied profile with an optional decoration at the unique fixed root.</summary>
    /// <param name="primary">One block per distinct trace orbit away from zero.</param>
    /// <param name="selfDual">Characteristic-two rational decoration, or null.</param>
    public SpCharacteristicTwoJordanClass ClassInfo(SpPrimary[] primary, SpCharacteristicTwoBlock? selfDual = null) =>
        new(Dimension, primary, selfDual);

    /// <summary>Counts primitive trace orbits of degree d by the splitting sign of X²−yX+1.</summary>
    /// <param name="degree">Positive trace Frobenius period d.</param>
    /// <param name="sign">+1 for split and −1 for nonsplit over the trace field.</param>
    /// <remarks>The trace y=0 is excluded. No finite field is selected by this polynomial computation.</remarks>
    public LaurentPolynomial OrbitCount(int degree, int sign) =>
        ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass.Square, characteristicTwo: true);

    private IEnumerable<SpCharacteristicTwoJordanClass> Enumerate()
    {
        for (var r = 0; r <= Rank; r++)
        {
            IEnumerable<SpCharacteristicTwoBlock?> choices;
            if (r == 0) choices = [null];
            else
            {
                if (!blocks.TryGetValue(r, out var labels)) blocks[r] = labels = SpCharacteristicTwoBlock.Choices(r);
                choices = labels;
            }
            foreach (var block in choices)
                foreach (var profile in PrimaryProfiles.Enumerate(Rank - r, signed: true, static (d, s, p) => new SpPrimary(d, s, p)))
                    yield return new(Dimension, profile, block);
        }
    }

    /// <summary>Enumerates only realizable shapes at a power of two, retaining supplied formal eigenvalue names.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <returns>The symbolic class profile and its positive exact multiplicity.</returns>
    public IEnumerable<(SpCharacteristicTwoJordanClass Class, BigInteger Multiplicity)> Specialize(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return Realizable();

        IEnumerable<(SpCharacteristicTwoJordanClass, BigInteger)> Realizable()
        {
            foreach (var label in ClassTypes)
            {
                var count = label.Multiplicity(fieldSize);
                if (count > 0) yield return (label, count);
            }
        }
    }

    /// <summary>Counts all rational classes without constructing a character table.</summary>
    /// <param name="fieldSize">Power of two of arbitrary-precision size.</param>
    public BigInteger ClassCount(BigInteger fieldSize) =>
        Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, item) => sum + item.Multiplicity);
}
