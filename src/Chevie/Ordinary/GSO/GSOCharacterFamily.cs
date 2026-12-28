namespace Chevie;

/// <summary>Connected similitude lift of a marked SO character at odd q.</summary>
public enum GSOExtension
{
    /// <summary>The marked extension in the ordered torus and symbol convention.</summary>
    Marked = 1,
    /// <summary>The marked extension tensored by the quadratic multiplier character.</summary>
    QuadraticTwist = -1,
    /// <summary>The single irreducible induced from an ordered pair of SO constituents.</summary>
    Induced = 0
}

/// <summary>Action of a determinant-reversing isometry on a connected GSO character.</summary>
public enum OrthogonalGraphAction
{
    /// <summary>The connected character is fixed.</summary>
    Invariant,
    /// <summary>The two proper SO embeddings are exchanged.</summary>
    Orientation,
    /// <summary>The marked lift and its quadratic multiplier twist are exchanged.</summary>
    Multiplier
}

/// <summary>A generator of the full coupled determinant/multiplier character group.</summary>
/// <remarks>These moduli describe the full character coordinates. The selector's
/// compressed omega input has half the full multiplier modulus.</remarks>
public sealed class GSOCharacterCoordinate
{
    /// <summary>Case-sensitive native name k1, k2, … or omega.</summary>
    public string Name { get; }
    /// <summary>Positive signed return degree, one for the multiplier.</summary>
    public int Degree { get; }
    /// <summary>+1 for a linear or multiplier generator, −1 for a unitary generator.</summary>
    public int Sign { get; }
    /// <summary>Full relation modulus q^degree−sign.</summary>
    public LaurentPolynomial Modulus { get; }
    /// <summary>For a unitary primary of size m, this generator times its modulus equals m times omega.</summary>
    public int? MultiplierPower { get; }
    internal GSOCharacterCoordinate(string name, int degree, int sign, int? multiplierPower = null) =>
        (Name, Degree, Sign, Modulus, MultiplierPower) =
        (name, degree, sign, LaurentPolynomial.Variable.Pow(degree) - sign, multiplierPower);
}

/// <summary>A native odd-field GSO ordinary family with its SO restriction and Clifford lift.</summary>
/// <remarks>The ordered restriction has one irreducible or the two distinct SO constituents.
/// Unreduced generator exponents are retained because unitary periods carry a multiplier phase.</remarks>
public sealed class GSOCharacterFamily
{
    private readonly Lazy<LaurentPolynomial> degree, multiplicity;
    /// <summary>Even vector dimension.</summary>
    public int Dimension => Orthogonal.Dimension;
    /// <summary>+1 for split and −1 for nonsplit.</summary>
    public int WittSign => Orthogonal.WittSign;
    /// <summary>Native ID scoped to GSO, dimension, Witt form, odd residue and character side.</summary>
    public string Id { get; }
    /// <summary>Native symbols, primary shapes, embedding/constituent marks and connected extension.</summary>
    public string Label { get; }
    /// <summary>First SO constituent, retaining its complete fixed-symbol and spinor metadata.</summary>
    public SOEvenCharacterFamily Orthogonal => Restriction[0];
    /// <summary>The exact restriction in + then − order for an induced pair, otherwise one SO row.</summary>
    public IReadOnlyList<SOEvenCharacterFamily> Restriction { get; }
    /// <summary>Marked extension, quadratic twist or the unique induced lift.</summary>
    public GSOExtension Extension { get; }
    /// <summary>Outer isometry action on this connected lift.</summary>
    public OrthogonalGraphAction GraphAction { get; }
    /// <summary>Order of the multiplier-twist stabilizer, two exactly for a two-constituent restriction.</summary>
    public int TwistStabilizer => Restriction.Count;
    /// <summary>Free reciprocal determinant orbits in native input order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Orthogonal.Orbits;
    /// <summary>Full determinant/multiplier relations, with omega last of modulus q−1.</summary>
    public IReadOnlyList<GSOCharacterCoordinate> Coordinates { get; }
    /// <summary>Compressed family inputs, with omega last of modulus (q−1)/2.</summary>
    /// <remarks>The connected lift records the other quadratic multiplier choice. These
    /// moduli do not authorize independently reducing coupled unitary starts.</remarks>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Unitary relation powers in free-orbit order, null on linear factors.</summary>
    public IReadOnlyList<int?> MultiplierPowers { get; }
    /// <summary>Pairs of equally signed, equal-degree coordinates that must have disjoint full orbits.</summary>
    public IReadOnlyList<(int Left, int Right)> DistinctOrbitPairs { get; }
    /// <summary>Exact available and required distinct orbit counts.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Orthogonal.Capacities;
    /// <summary>Exact family count, including (q−1)/2 compressed multiplier choices.</summary>
    public LaurentPolynomial Multiplicity => multiplicity.Value;
    /// <summary>Positive generic irreducible degree; induction sums both SO constituent degrees.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal GSOCharacterFamily(FamilyIdentity identity, int index, SOEvenCharacterFamily[] restriction, GSOExtension extension)
    {
        Restriction = Array.AsReadOnly(restriction);
        Extension = extension;
        var positive = Orthogonal.Positive?.IsDegenerate ?? true;
        var negative = Orthogonal.Negative?.IsDegenerate ?? true;
        GraphAction = positive && negative ? OrthogonalGraphAction.Orientation :
            positive ? OrthogonalGraphAction.Multiplier : OrthogonalGraphAction.Invariant;
        var lift = extension switch { GSOExtension.Marked => "1", GSOExtension.QuadraticTwist => "-1", _ => "induced" };
        Label = Orthogonal.Label + " GSO " + lift;
        Id = identity.Id("character", index, Label);
        MultiplierPowers = Array.AsReadOnly(Orbits.Select(o => o.Sign == -1 ? (int?)o.Partition.Sum() : null).ToArray());
        Coordinates = Array.AsReadOnly(Orbits.Select((o, i) =>
            new GSOCharacterCoordinate(o.Name, o.Degree, o.Sign, MultiplierPowers[i]))
            .Append(new("omega", 1, 1)).ToArray());
        var half = (LaurentPolynomial.Variable - 1) * new Rational(1, 2);
        Inputs = Array.AsReadOnly(Coordinates.Select((c, i) =>
            (c.Name, i == Coordinates.Count - 1 ? half : c.Modulus)).ToArray());
        var distinct = new List<(int, int)>();
        for (var i = 0; i < Orbits.Count; i++)
            for (var j = i + 1; j < Orbits.Count; j++)
                if (Orbits[i].Degree == Orbits[j].Degree && Orbits[i].Sign == Orbits[j].Sign) distinct.Add((i, j));
        DistinctOrbitPairs = distinct.AsReadOnly();
        degree = new(() => Restriction.Aggregate(LaurentPolynomial.Zero, (sum, row) => sum + row.Degree));
        multiplicity = new(() => Orthogonal.Multiplicity * half);
    }
}
