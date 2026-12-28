using System.Numerics;

namespace Chevie;

// GOClassRecords.ts and ConstrainedSpecialization.ts: shared marked GO/GSO domain (MIT).
internal static class OrthogonalSimilitudeDomain
{
    internal static IReadOnlyDictionary<string, Rational> Marked(BigInteger q, int residue, MultiplierSquareClass branch,
        IReadOnlyList<(string Name, long FieldDegree)> inputs, IReadOnlyList<GSpTraceOrbit> primary,
        bool selfDualFixed, int scalarOrder, IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        SelectorFields.OddResidue(q, residue);
        PrimePower.Validate(q, native: true);
        var (values, _) = SelectorPhases.Snapshot(eigenvalues, inputs.Count, i => inputs[i].Name);
        var mu = values["mu"]; var c = values["c"];
        if (!Mod((q - 1) * mu).IsZero) throw Invalid("The multiplier must lie in the base field.");
        var square = Mod((q - 1) * mu * new Rational(1, 2)).IsZero;
        if (square != (branch == MultiplierSquareClass.Square))
            throw Invalid("The marked multiplier has a different square class.");
        if (!Mod(2 * c - mu).IsZero) throw Invalid("The marked root must square to the multiplier.");
        if (square ? !Mod((q - 1) * c).IsZero : !Mod((q - 1) * c - new Rational(1, 2)).IsZero)
            throw Invalid("The marked root must have its prescribed rational or quadratic Frobenius return.");
        var traceMultiplier = square ? Rational.Zero : mu;
        GSpValueDomain.ValidatePrimary(primary, q, values, traceMultiplier);
        SymplecticScalarAction.Validate(Spectrum(), selfDualFixed, scalarOrder, nameof(eigenvalues));
        return values;

        IEnumerable<(Rational, IReadOnlyList<int>)> Spectrum()
        {
            foreach (var p in primary)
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
