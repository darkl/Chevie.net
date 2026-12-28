namespace Chevie;

/// <summary>A characteristic-two GSp ordinary family, with an independent multiplier character.</summary>
/// <remarks>The underlying Sp row and every ordered symbol remain unchanged. There is no
/// quadratic self-twist; the final input omega has modulus q−1 and scalar weight two.</remarks>
public sealed class GSpCharacteristicTwoCharacterFamily
{
    internal SpCharacteristicTwoCharacterFamily Isometry { get; }
    /// <summary>Replayable native GSp identity, distinct from the Sp identity.</summary>
    public string Id { get; }
    /// <summary>Native ordered symbol and signed primary shapes.</summary>
    public string Label => Isometry.Label;
    /// <summary>Positive dual fixed symbol, including nonprincipal rows.</summary>
    public ReciprocalSymbol PositiveSymbol => Isometry.PositiveSymbol;
    /// <summary>Free determinant coordinates before omega.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Isometry.Orbits;
    /// <summary>Free determinant moduli followed by the multiplier character omega.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Exact family multiplicity over all multiplier characters.</summary>
    public LaurentPolynomial Multiplicity => Isometry.Multiplicity * (LaurentPolynomial.Variable - 1);
    /// <summary>Unchanged Sp degree, independent of omega.</summary>
    public LaurentPolynomial Degree => Isometry.Degree;
    /// <summary>Orbit supply conditions on the free determinants.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Isometry.Capacities;
    /// <summary>Scalar weights of the free determinants, all zero; omega contributes twice its exponent.</summary>
    public IReadOnlyList<int> ScalarWeights { get; }
    /// <summary>Multiplier twist stabilizer, equal to one in characteristic two.</summary>
    public int TwistStabilizer => 1;
    internal GSpCharacteristicTwoCharacterFamily(FamilyIdentity identity, int index, SpCharacteristicTwoCharacterFamily basis)
    {
        Isometry = basis;
        Id = identity.Id("character", index, basis.Label);
        Inputs = Array.AsReadOnly(basis.Inputs.Append(("omega", LaurentPolynomial.Variable - 1)).ToArray());
        ScalarWeights = Array.AsReadOnly(new int[basis.Orbits.Count]);
    }
}

/// <summary>A characteristic-two GSp class family over all nonzero multipliers.</summary>
public sealed class GSpCharacteristicTwoClassFamily
{
    /// <summary>Replayable native GSp class identity.</summary>
    public string Id { get; }
    /// <summary>Square branch, unique-root label and signed primary shapes.</summary>
    public string Label { get; }
    /// <summary>Fixed-multiplier Jordan profile with derived square root.</summary>
    public GSpCharacteristicTwoJordanClass Class { get; }
    /// <summary>Original class eigenvalue orbits, with their prescribed multiplier norm.</summary>
    public IReadOnlyList<GSpTraceOrbit> Orbits => Class.Primary;
    /// <summary>Exactly the original multiplier and free eigenvalue names.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Class.Inputs;
    /// <summary>Family multiplicity over all q−1 multipliers.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity * (LaurentPolynomial.Variable - 1);
    /// <summary>Orbit capacity conditions, independent of the multiplier.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Class.OrbitCapacities;
    /// <summary>Full rational centralizer in GSp.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Cardinality of one rational class.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;
    /// <summary>Singleton rational-label tuple; characteristic two has no similitude fusion.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    internal GSpCharacteristicTwoClassFamily(FamilyIdentity identity, int index,
        GSpCharacteristicTwoJordanClass label, string isometryLabel)
    {
        Class = label;
        Label = ("square " + isometryLabel).Trim();
        Id = identity.Id("class", index, Label);
        Representatives = Array.AsReadOnly<IReadOnlyList<string>>([Array.AsReadOnly(
            label.SelfDual is { } b ? new[] { b.UnipotentLabel } : [])]);
    }
}
