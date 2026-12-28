using System.Globalization;

namespace Chevie;

/// <summary>A compressed ordinary GSp class family over one odd-field residue branch.</summary>
/// <remarks>The multiplier varies over the selected square class. A single simultaneous
/// similitude acts on all rational self-dual labels. Each free mark denotes one supplied trace orbit.</remarks>
public sealed class GSpClassFamily
{
    private readonly Lazy<LaurentPolynomial> multiplicity;
    /// <summary>Native replay ID bound to GSp, rank, field residue, side, index and label.</summary>
    public string Id { get; }
    /// <summary>Multiplier branch, rooted rational labels and comma-separated primary shapes.</summary>
    public string Label { get; }
    /// <summary>Canonical fixed-multiplier profile used by the supplied-class evaluator.</summary>
    public GSpJordanClass Class { get; }
    /// <summary>Square or nonsquare branch of the base-field multiplier.</summary>
    public MultiplierSquareClass MultiplierSquareClass => Class.Catalog.MultiplierSquareClass;
    /// <summary>Free trace orbits, retaining their actual multiplier norm and partitions.</summary>
    public IReadOnlyList<GSpTraceOrbit> Orbits => Class.Primary;
    /// <summary>Case-sensitive names in native selector order: mu, occupied rho, then free primaries.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Equivalent rational-label tuples under one common similitude, including the empty tuple.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    /// <summary>Number of members in this family, summed over (q−1)/2 multipliers in its branch.</summary>
    /// <remarks>Apply the field and capacity conditions when evaluating this polynomial.</remarks>
    public LaurentPolynomial Multiplicity => multiplicity.Value;
    /// <summary>Full rational GSp centralizer order of one marked class.</summary>
    public LaurentPolynomial CentralizerOrder => Class.CentralizerOrder;
    /// <summary>Size of one rational GSp conjugacy class.</summary>
    public LaurentPolynomial ClassSize => Class.ClassSize;
    /// <summary>Required and available distinct trace orbits in each signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Class.OrbitCapacities;
    /// <summary>Formal trace summands x and mu/x in free-primary order.</summary>
    public IEnumerable<(SpDeterminantPower Element, IReadOnlyList<SpDeterminantPower> Reciprocal)> TracePairs =>
        Orbits.Select(o => o.TracePair());

    internal GSpClassFamily(FamilyIdentity identity, int index, GSpJordanClass label)
    {
        Class = label;
        var branch = label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? "square" : "nonsquare";
        var parts = new List<string> { branch };
        parts.AddRange(label.SelfDual.Select(b => b.Root.ToString().ToLowerInvariant() + " " + b.UnipotentLabel));
        parts.AddRange(label.Primary.Select(p => FormattableString.Invariant(
            $"{(p.Sign == 1 ? "+" : "−")}{p.Degree}[{string.Join(',', p.Partition.Select(i => i.ToString(CultureInfo.InvariantCulture)))}]")));
        Label = string.Join(' ', parts);
        Id = identity.Id("class", index, Label);
        var inputs = new List<(string, long)> { (label.Catalog.Multiplier.Name!, 1) };
        if (label.SelfDual.Count != 0) inputs.Add((label.Catalog.SquareRootName!, label.Catalog.SquareRootFieldDegree));
        inputs.AddRange(label.Primary.Select(p => (p.Name, p.FieldDegree)));
        Inputs = inputs.AsReadOnly();
        Representatives = label.SimilitudeOrbit.Count == 0 ?
            Array.AsReadOnly<IReadOnlyList<string>>([Array.Empty<string>()]) : label.SimilitudeOrbit;
        multiplicity = new(() => label.ClassMultiplicity * (LaurentPolynomial.Variable - 1) * new Rational(1, 2));
    }
}
