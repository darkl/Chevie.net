using System.Numerics;

namespace Chevie;

/// <summary>An individual center-trivial Sp irreducible descended to the finite image PSp at odd q.</summary>
/// <remarks>The negative beta sets retain their order. Determinant starts have explicit
/// parity marks; the scalar offset plus their weighted sum is even on this residue branch.</remarks>
public sealed class PSpCharacterFamily
{
    private readonly Lazy<LaurentPolynomial> degree;
    internal ReciprocalRow Data { get; }
    /// <summary>Native versioned PSp character ID in this rank and residue.</summary>
    public string Id { get; }
    /// <summary>Native ordered symbols, primary partitions and parity labels.</summary>
    public string Label { get; }
    /// <summary>Dual +1 symbol, including the rank-zero symbol.</summary>
    public ReciprocalSymbol PositiveSymbol => Data.Positive;
    /// <summary>Individual ordered dual −1 symbol, or null.</summary>
    public ReciprocalSymbol? NegativeSymbol => Data.Negative;
    /// <summary>Free reciprocal determinant coordinates in k1, k2, … order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Data.Profile.Orbits;
    /// <summary>+1 selects even determinant starts and −1 odd starts.</summary>
    public IReadOnlyList<int> QuadraticSigns { get; }
    /// <summary>Free coordinate names and moduli q^d−sign, with no multiplier coordinate.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Existence conditions for distinct parameters in each parity pool.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities { get; }
    /// <summary>Fixed scalar contribution (r(q−1)+1−w)/2 of the negative factor, or zero.</summary>
    public LaurentPolynomial ScalarOffset { get; }
    /// <summary>Partition sizes multiplying the free determinant starts in the scalar sign.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }
    /// <summary>Exact number of irreducibles of this marked shape.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Positive degree of one individual irreducible.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal PSpCharacterFamily(FamilyIdentity identity, int index, int rank, ReciprocalRow row,
        ReciprocalDescent.Assignment assignment)
    {
        (Data, Multiplicity) = (row, assignment.Multiplicity);
        QuadraticSigns = Array.AsReadOnly(assignment.Signs);
        Capacities = Array.AsReadOnly(assignment.Capacities);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).ToArray());
        ScalarOffset = ReciprocalDescent.ScalarOffset(row.Negative);
        ScalarWeights = Array.AsReadOnly(Orbits.Select(o => o.Partition.Sum()).ToArray());
        var parts = new List<string> { ReciprocalLabels.Symbol(row.Positive) };
        if (row.Negative != null) parts.Add("−1 " + ReciprocalLabels.Symbol(row.Negative));
        parts.AddRange(Orbits.Select(p => ReciprocalLabels.Primary(p.Degree, p.Sign, p.Partition)));
        if (Orbits.Count != 0) parts.Add(string.Join(',', assignment.Signs.Select(s => s == 1 ? "even" : "odd")));
        Label = string.Join(' ', parts);
        Id = identity.Id("character", index, Label);
        degree = new(() => JordanDegree.Symplectic(rank, row.Positive, row.Negative,
            Orbits.Select(o => new SpCharacterFactor(o.Name, o.Degree, o.Sign, o.Partition.ToArray())).ToArray(),
            individual: true));
    }

    internal void Validate(BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        ReciprocalDescent.ValidateParity(QuadraticSigns, digits, nameof(digits));
        var seen = new HashSet<Rational>();
        for (var i = 0; i < Orbits.Count; i++)
        {
            var orbit = Orbits[i];
            SpCharacterDomain.CheckOrbit(seen, q, new Rational(digits[i], BigInteger.Pow(q, orbit.Degree) - orbit.Sign),
                orbit.Degree, orbit.Sign, nameof(digits));
        }
    }
}
