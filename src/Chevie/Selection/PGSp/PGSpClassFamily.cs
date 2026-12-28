namespace Chevie;

/// <summary>A rational class family of the full adjoint group PGSp(2n,q) at odd q.</summary>
/// <remarks>The scalar stabilizer preserves complete primary partitions and the joint rational
/// rooted tuple. The finite image Sp/{±I} is an index-two subgroup of this group.</remarks>
public sealed class PGSpClassFamily
{
    private readonly GSpClassFamily cover;
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly Lazy<LaurentPolynomial> classSize;
    /// <summary>Native versioned class ID in this rank and residue branch.</summary>
    public string Id { get; }
    /// <summary>Native multiplier branch, scalar order, rational roots and primary shapes.</summary>
    public string Label { get; }
    /// <summary>Canonical decorated GSp lift under root exchange and the common similitude action.</summary>
    public GSpJordanClass Lift => cover.Class;
    /// <summary>Square class of the lift multiplier.</summary>
    public MultiplierSquareClass MultiplierSquareClass => cover.MultiplierSquareClass;
    /// <summary>Order one or two of the rational scalar stabilizer.</summary>
    public int ScalarOrder { get; }
    /// <summary>Whether exchanging the roots preserves the entire rational tuple modulo one similitude.</summary>
    public bool SelfDualFixed { get; }
    /// <summary>Joint rational-label orbit in the canonical lift.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives => cover.Representatives;
    /// <summary>Free trace primaries, retaining their partitions and norm data.</summary>
    public IReadOnlyList<GSpTraceOrbit> Orbits => cover.Orbits;
    /// <summary>Native named inputs: mu, occupied rho, then free primaries.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => cover.Inputs;
    /// <summary>Base trace-pool existence conditions.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => cover.Capacities;
    /// <summary>Exact quotient-family multiplicity on the selected q modulo four branch.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Full PGSp rational centralizer, including the scalar component once.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one rational PGSp class.</summary>
    public LaurentPolynomial ClassSize => classSize.Value;

    internal PGSpClassFamily(FamilyIdentity identity, int index, GSpClassFamily cover,
        int scalarOrder, bool selfDualFixed, LaurentPolynomial multiplicity)
    {
        (this.cover, ScalarOrder, SelfDualFixed, Multiplicity) = (cover, scalarOrder, selfDualFixed, multiplicity);
        var space = cover.Label.IndexOf(' ');
        if (space < 0) space = cover.Label.Length;
        Label = cover.Label.Insert(space, " scalar order " + scalarOrder);
        Id = identity.Id("class", index, Label);
        centralizer = new(() => cover.CentralizerOrder.DivideExact(LaurentPolynomial.Variable - 1) * scalarOrder);
        classSize = new(() => cover.ClassSize * new Rational(1, scalarOrder));
    }
}
