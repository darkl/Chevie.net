using System.Numerics;
using System.Text.Json;

namespace Chevie;

/// <summary>A rational Jordan profile for split Sp(2n,q) in characteristic two.</summary>
/// <remarks>Free trace primaries exclude y=0 and have multiplier one. The only
/// self-dual root is one, with its full epsilon and rational-component decoration.</remarks>
public sealed class SpCharacteristicTwoJordanClass
{
    internal ReciprocalProfile Profile { get; }
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Positive even defining dimension 2n.</summary>
    public int Dimension { get; }
    /// <summary>Free primaries in native degree, sign, size and partition order, named x1, x2, …</summary>
    public IReadOnlyList<(string Orbit, SpPrimary Block)> Primary { get; }
    /// <summary>Decoration at the unique self-dual root, or null when it is absent.</summary>
    public SpCharacteristicTwoBlock? SelfDual { get; }
    /// <summary>Canonical native profile name, retaining the unique root and exact rational label.</summary>
    public string TypeName { get; }
    /// <summary>True when all primary and fixed-space Jordan blocks have size one.</summary>
    public bool IsSemisimple => Primary.All(p => p.Block.Partition[0] == 1) &&
        (SelfDual == null || SelfDual.Partition[0] == 1);
    /// <summary>Required and available distinct trace orbits, with characteristic-two Artin–Schreier counts.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => Profile.Supply.Capacities;
    /// <summary>Exact number of rational classes of this decorated profile.</summary>
    public LaurentPolynomial ClassMultiplicity => Profile.Supply.Multiplicity.Value;
    /// <summary>Full rational centralizer order of one class.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Cardinality of one rational class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    /// <summary>Copies and sorts the primary factors and checks the complete defining dimension.</summary>
    /// <param name="dimension">Positive even dimension 2n.</param>
    /// <param name="primary">One decoration per distinct nonzero trace orbit.</param>
    /// <param name="selfDual">Optional decoration on the unique fixed eigenspace.</param>
    /// <exception cref="ArgumentException">The factors do not fill the dimension.</exception>
    public SpCharacteristicTwoJordanClass(int dimension, SpPrimary[] primary, SpCharacteristicTwoBlock? selfDual = null)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        ArgumentNullException.ThrowIfNull(primary);
        long rank = selfDual?.Rank ?? 0;
        foreach (var p in primary)
        {
            ArgumentNullException.ThrowIfNull(p, nameof(primary));
            rank = checked(rank + (long)p.Degree * p.Multiplicity);
        }
        if (rank != dimension / 2) throw new ArgumentException("The primary factors must fill the symplectic dimension.", nameof(primary));
        (Dimension, SelfDual) = (dimension, selfDual);
        var sorted = primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        Profile = new(sorted, 'x', characteristicTwo: true);
        Primary = Array.AsReadOnly(sorted.Select((p, i) => (Profile.Orbits[i].Name, p)).ToArray());
        TypeName = "square|" + JsonSerializer.Serialize(new {
            primary = sorted.Select(p => new { degree = p.Degree, sign = p.Sign, partition = p.Partition }),
            selfDual = selfDual is { } b ?
                new[] { new { root = "unique", rank = b.Rank, unipotentLabel = b.UnipotentLabel } } : []
        });
        centralizer = new(() =>
        {
            var order = selfDual?.Centralizer ?? LaurentPolynomial.One;
            foreach (var p in sorted)
                order *= TypeAJordanData.PrimaryCentralizer(p.Partition, p.Degree, unitaryReturn: p.Sign == -1);
            return order;
        });
        size = new(() => SpJordanClass.GroupOrder(dimension / 2).DivideExact(CentralizerOrder));
    }

    /// <summary>Counts this shape at a power of two; zero denotes insufficient distinct trace orbits.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two, at least two.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return FamilyCount.Evaluate(fieldSize, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Checks supplied class turns for full disjoint reciprocal orbits and exact signed returns.</summary>
    /// <param name="fieldSize">Power of two, of arbitrary precision.</param>
    /// <param name="phases">Rational turns in Primary order; no mark is needed at the unique fixed root.</param>
    public void ValidateOrbits(BigInteger fieldSize, IReadOnlyList<Rational> phases) => Profile.ValidateOrbits(fieldSize, phases);
}
