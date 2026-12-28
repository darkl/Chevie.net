namespace Chevie;

/// <summary>A rational class family of the finite image Sp(2n,q)/{±I} at odd q.</summary>
/// <remarks>Individual Sp fixed-space labels are retained. Only scalar negation identifies
/// lifts; a nonsquare similitude does not fuse their rational marks.</remarks>
public sealed class PSpClassFamily
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Native versioned PSp class ID, including rank, residue and scalar stratum.</summary>
    public string Id { get; }
    /// <summary>Native scalar order, individual rooted labels and primary shapes.</summary>
    public string Label { get; }
    /// <summary>Canonical decorated Sp lift under scalar negation.</summary>
    public SpJordanClass Lift { get; }
    /// <summary>One or two, according to whether negation preserves this decorated rational lift.</summary>
    public int ScalarOrder { get; }
    /// <summary>Whether exchanging the two fixed spaces preserves their individual rational labels.</summary>
    public bool SelfDualFixed { get; }
    /// <summary>The single individual tuple in fixed-space order; no similitude fusion is applied.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    /// <summary>Free trace primaries in native order, with formal names x1, x2, …</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits { get; }
    /// <summary>Exactly the required class eigenvalue names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Base trace-pool capacity conditions.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Lift.OrbitCapacities;
    /// <summary>Exact number of projective classes in this decorated scalar stratum.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Centralizer order ScalarOrder·|C_Sp(lift)|/2 in finite-image PSp.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one PSp class, equal to the Sp lift size divided by ScalarOrder.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal PSpClassFamily(FamilyIdentity identity, int index, SpJordanClass lift,
        int scalarOrder, bool selfDualFixed, LaurentPolynomial multiplicity)
    {
        (Lift, ScalarOrder, SelfDualFixed, Multiplicity) = (lift, scalarOrder, selfDualFixed, multiplicity);
        Orbits = Array.AsReadOnly(lift.Primary.Select(p => new ReciprocalOrbit(p.Block, p.Orbit)).ToArray());
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.FieldDegree)).ToArray());
        Representatives = Array.AsReadOnly<IReadOnlyList<string>>(
            [Array.AsReadOnly(lift.SelfDual.Select(b => b.UnipotentLabel).ToArray())]);
        var parts = new List<string> { "scalar order " + scalarOrder };
        parts.AddRange(lift.SelfDual.Select(b => (b.Root == 1 ? "plus " : "minus ") + b.UnipotentLabel));
        parts.AddRange(Orbits.Select(p => ReciprocalLabels.Primary(p.Degree, p.Sign, p.Partition)));
        Label = string.Join(' ', parts);
        Id = identity.Id("class", index, Label);
        centralizer = new(() => lift.CentralizerOrder * new Rational(scalarOrder, 2));
        size = new(() => lift.ClassSize * new Rational(1, scalarOrder));
    }
}
