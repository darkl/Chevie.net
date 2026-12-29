using System.Numerics;

namespace Chevie;

// The covering and projective catalogs use the same orbit constraints.
// The polynomial depends on whether a multiplier is fixed or divided out.
internal readonly record struct OrthogonalClassCount(LaurentPolynomial Formula,
    IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities)
{
    internal BigInteger Evaluate(BigInteger q) =>
        FamilyCount.Evaluate(q, Formula, Capacities.Select(c => (c.Required, c.Available)));
}

// GOClassRecords.ts and ConstrainedSpecialization.ts (MIT). A decorated
// spectrum belongs to full GO. Its proper determinant frame is chosen later.
internal sealed class OrthogonalSimilitudeDomain
{
    private readonly int residue;
    private readonly MultiplierSquareClass branch;
    private readonly Lazy<(LaurentPolynomial Fixed, LaurentPolynomial Projective)> counts;
    internal IReadOnlyList<GSpTraceOrbit> Primary { get; }
    internal IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    internal IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities { get; }
    internal bool SelfDualFixed { get; }
    internal int FullScalarOrder { get; }
    internal bool IsSemisimple { get; }
    internal string SourceName { get; }
    internal OrthogonalClassCount FixedMultiplier => new(counts.Value.Fixed, Capacities);
    internal OrthogonalClassCount Projective => new(counts.Value.Projective, Capacities);

    internal OrthogonalSimilitudeDomain(GOProfile profile, int fullScalarOrder, int residue)
    {
        (this.residue, branch) = (residue, profile.Branch);
        FullScalarOrder = fullScalarOrder;
        SelfDualFixed = profile.SelfDualFixed;
        SourceName = GOProfileName.Create(profile, fullScalarOrder);
        IsSemisimple = (profile.Positive?.Identity ?? true) && (profile.Negative?.Identity ?? true) &&
            (profile.Exchanged?.Identity ?? true) && profile.Primary.All(p => p.Partition[0] == 1);
        var square = branch == MultiplierSquareClass.Square;
        var multiplier = square ? GSpMultiplier.One : new GSpMultiplier("mu");
        Primary = Array.AsReadOnly(profile.Primary.Select((p, i) =>
            new GSpTraceOrbit(p, OrdinaryCharacterSelector.Name('x', i), multiplier)).ToArray());
        Inputs = Array.AsReadOnly(new[] { ("mu", 1L), ("c", square ? 1L : 2L) }
            .Concat(Primary.Select(p => (p.Name, p.FieldDegree))).ToArray());

        LaurentPolynomial OrbitCount(int degree, int sign) => ReciprocalCounts.OrbitCount(degree, sign, branch);
        var supply = new ReciprocalSupply(profile.Primary, OrbitCount);
        Capacities = supply.Capacities;
        counts = new(() =>
        {
            // For either quotient the trace count uses the full stabilizer.
            // When negation exchanges proper frames both contribute to one
            // PSO family. Only the class size and scalar fiber use the proper order.
            var projective = TraceNegationCounts.Projective(profile.Primary, supply.Multiplicity.Value,
                OrbitCount, branch, SelfDualFixed, fullScalarOrder, residue);
            return (projective * new Rational(2, fullScalarOrder), projective);
        });
    }

    internal IReadOnlyDictionary<string, Rational> Marked(BigInteger q, IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        SelectorFields.OddResidue(q, residue);
        PrimePower.Validate(q, native: true);
        var (values, _) = SelectorPhases.Snapshot(eigenvalues, Inputs.Count, i => Inputs[i].Name);
        var mu = values["mu"];
        var c = values["c"];
        if (!Mod((q - 1) * mu).IsZero) throw Invalid("The multiplier must lie in the base field.");
        var square = Mod((q - 1) * mu * new Rational(1, 2)).IsZero;
        if (square != (branch == MultiplierSquareClass.Square))
            throw Invalid("The marked multiplier has a different square class.");
        if (!Mod(2 * c - mu).IsZero) throw Invalid("The marked root must square to the multiplier.");
        if (square ? !Mod((q - 1) * c).IsZero : !Mod((q - 1) * c - new Rational(1, 2)).IsZero)
            throw Invalid("The marked root must have its prescribed rational or quadratic Frobenius return.");
        var traceMultiplier = square ? Rational.Zero : mu;
        GSpValueDomain.ValidatePrimary(Primary, q, values, traceMultiplier);
        ReciprocalScalarAction.Validate(Spectrum(), SelfDualFixed, FullScalarOrder, nameof(eigenvalues));
        return values;

        IEnumerable<(Rational, IReadOnlyList<int>)> Spectrum()
        {
            foreach (var p in Primary)
                for (var j = 0; j < p.Degree; j++)
                {
                    var phase = values[p.Name] * BigInteger.Pow(q, j);
                    yield return (phase, p.Partition);
                    yield return (traceMultiplier - phase, p.Partition);
                }
        }
        static Rational Mod(Rational value) => TypeAClassPhases.ModuloOne(value);
        static ArgumentException Invalid(string message) => new(message, "eigenvalues");
    }
}
