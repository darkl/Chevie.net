namespace Chevie;

/// <summary>An ordered ordinary character family of a characteristic-two symplectic quotient.</summary>
/// <remarks>Every Sp row descends. The unique center-trivial GSp extension has omega=0;
/// no multiplier exponent is a public input of this family.</remarks>
public sealed class ProjectiveSymplecticCharacteristicTwoCharacterFamily
{
    internal GSpCharacteristicTwoCharacterFamily Lift { get; }
    /// <summary>Finite-image or full adjoint lift convention.</summary>
    public SymplecticQuotientKind Quotient { get; }
    /// <summary>Native replay identity, retaining the quotient and side.</summary>
    public string Id { get; }
    /// <summary>Native ordered symbol and free primary shapes.</summary>
    public string Label => Lift.Label;
    /// <summary>Positive dual fixed symbol, including nonprincipal rows.</summary>
    public ReciprocalSymbol PositiveSymbol => Lift.PositiveSymbol;
    /// <summary>Free determinant coordinates.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>Exactly the free determinant moduli, without omega.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Exact family multiplicity, equal to its Sp multiplicity.</summary>
    public LaurentPolynomial Multiplicity => Lift.Isometry.Multiplicity;
    /// <summary>Positive generic degree.</summary>
    public LaurentPolynomial Degree => Lift.Degree;
    /// <summary>Orbit capacities for the free parameters.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Lift.Capacities;
    /// <summary>Zero scalar weights on the normalized free determinants.</summary>
    public IReadOnlyList<int> ScalarWeights => Lift.ScalarWeights;
    /// <summary>One for the adjoint multiplier chart; absent on the finite-image chart.</summary>
    public int? TwistStabilizer { get; }
    internal ProjectiveSymplecticCharacteristicTwoCharacterFamily(FamilyIdentity identity, int index,
        GSpCharacteristicTwoCharacterFamily lift, SymplecticQuotientKind quotient)
    {
        (Lift, Quotient) = (lift, quotient); Id = identity.Id("character", index, lift.Label);
        Inputs = Array.AsReadOnly(lift.Inputs.Take(lift.Inputs.Count - 1).ToArray());
        TwistStabilizer = quotient == SymplecticQuotientKind.Adjoint ? 1 : null;
    }
}

/// <summary>A native marked quotient class family without scalar or similitude fusion.</summary>
public sealed class ProjectiveSymplecticCharacteristicTwoClassFamily
{
    /// <summary>Native class replay identity.</summary>
    public string Id { get; }
    /// <summary>Native lift convention and complete rational marking.</summary>
    public string Label { get; }
    /// <summary>Intrinsic quotient Jordan profile and its lift chart.</summary>
    public ProjectiveSymplecticCharacteristicTwoJordanClass Class { get; }
    /// <summary>Original free eigenvalue orbits.</summary>
    public IReadOnlyList<GSpTraceOrbit> Orbits => Class.Primary;
    /// <summary>Original lift variable names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Class.Inputs;
    /// <summary>Exact family multiplicity, with scalar order one.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity;
    /// <summary>Full rational quotient centralizer order.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Rational class cardinality.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;
    /// <summary>Trace orbit capacity conditions.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Class.OrbitCapacities;
    internal ProjectiveSymplecticCharacteristicTwoClassFamily(FamilyIdentity identity, int index,
        ProjectiveSymplecticCharacteristicTwoJordanClass label, string nativeLabel) =>
        (Id, Label, Class) = (identity.Id("class", index, nativeLabel), nativeLabel, label);
}
