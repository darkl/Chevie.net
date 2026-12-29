using System.Numerics;
using static Chevie.TypeAClassPhases;

namespace Chevie;

/// <summary>Equality test −αᵢ = Fᵏ(αⱼ) or its inverse, indexed among free primaries only.</summary>
public sealed class SpinNegationTest
{
    /// <summary>Zero-based target j in free primary order.</summary>
    public int Target { get; }
    /// <summary>Frobenius exponent k.</summary>
    public int Power { get; }
    /// <summary>Whether to invert the target conjugate.</summary>
    public bool Inverse { get; }
    /// <summary>Reversed hyperbolic planes, including Jordan multiplicity.</summary>
    public int Reversals { get; }
    /// <summary>True when the supplied parameter names and signs force this equality.</summary>
    public bool Forced { get; }

    internal SpinNegationTest(int target, int power, bool inverse, int reversals, bool forced) =>
        (Target, Power, Inverse, Reversals, Forced) = (target, power, inverse, reversals, forced);
}

// SpinClassTransport.ts (MIT, PROVENANCE.md). Primitive disjointness makes
// the tests in each row mutually exclusive. A full match is an involution.
internal static class SpinNegation
{
    internal static IReadOnlyList<IReadOnlyList<SpinNegationTest>> Tests(
        SpinClassFusion fusion, SpinFreePrimary[] free)
    {
        var rows = new List<IReadOnlyList<SpinNegationTest>>();
        for (var i = 0; i < free.Length; i++)
            rows.Add(Choices(i));
        return rows.AsReadOnly();

        IReadOnlyList<SpinNegationTest> Choices(int i)
        {
            var source = free[i];
            var block = source.Block;
            var parameters = fusion.FreeParameters;
            var field = fusion.Projection.Field;
            var choices = new List<SpinNegationTest>();
            var opposite = source.OppositeSign(field);
            for (var j = 0; j < free.Length; j++)
            {
                var other = free[j];
                if (other.Block.Degree != block.Degree || other.Block.Sign != block.Sign ||
                    other.QuadraticSign != opposite || !other.Partition.SequenceEqual(source.Partition)) continue;
                // The alias check on the input permits a repeated name only on opposite sides.
                if (i != j && parameters[i].Name == parameters[j].Name)
                    return Array.AsReadOnly(new SpinNegationTest[] { new(j, 0, false, 0, true) });

                for (var power = 0; power < block.Degree; power++)
                for (var bit = 0; bit < 2; bit++)
                {
                    var inverse = bit == 1;
                    if (i == j && !SelfMatch(source, power, inverse, field)) continue;
                    // A unitary return crosses the reciprocal side on each wrap.
                    var reversed = block.Sign == -1 ? power : 0;
                    if (inverse) reversed = block.Degree - reversed;
                    choices.Add(new(j, power, inverse, checked(block.Multiplicity * reversed), false));
                }
            }
            return choices.AsReadOnly();
        }
    }

    private static bool SelfMatch(SpinFreePrimary b, int power, bool inverse, SpinField field)
    {
        if (power == 0)
            return b.Block.Degree == 1 && inverse && b.Block.Sign == field.MinusOneSign &&
                   b.QuadraticSign == field.TwoSign;
        // Twice the shift is zero on trace orbits. A nonzero half-period
        // requires linear return and fixes the quadratic sign.
        return 2 * power == b.Block.Degree && b.Block.Sign == 1 &&
               b.QuadraticSign == (inverse ? 1 : -1) * field.MinusPower(power);
    }

    internal static IReadOnlyList<SpinFusionBranch> Branches(SpinClassFusion fusion, SpinFreePrimary[] free)
    {
        var v = fusion.Projection;
        if (!fusion.Center.Volumes)
            return Array.AsReadOnly(new SpinFusionBranch[] { new(fusion, SpinNegationKind.NoVolume) });
        var branches = new List<SpinFusionBranch>();
        var matched = v.Positive == null && v.Negative == null ||
            v.Positive is { } p && v.Negative is { } m &&
            p.Partition.SequenceEqual(m.Partition) && p.Signs.SequenceEqual(m.Signs);
        var forced = false;
        if (matched)
        {
            var residues = MatchingResidues(free, fusion.Matches, out forced);
            if (v.Orientation == SOOrientation.Unique && residues.Length != 0)
                branches.Add(new(fusion, SpinNegationKind.Fixed, residues));
            else if (v.Dimension % 4 == 0)
                foreach (var r in residues)
                    if (r % 2 == 0) branches.Add(new(fusion, SpinNegationKind.Fixed, r));
        }
        if (!forced || branches.Count == 0) branches.Add(new(fusion, SpinNegationKind.Distinct));
        return branches.AsReadOnly();
    }

    // Remove forced pairs first. An odd group of like primaries needs one
    // singleton. At most one singleton can use the order-four pair.
    private static int[] MatchingResidues(SpinFreePrimary[] free, IReadOnlyList<IReadOnlyList<SpinNegationTest>> rows,
        out bool forced)
    {
        var remaining = Enumerable.Repeat(true, free.Length).ToArray();
        var total = 0;
        var variable = false;
        var orderFour = false;
        for (var i = 0; i < rows.Count; i++)
        {
            if (!remaining[i] || rows[i].FirstOrDefault() is not { Forced: true } test) continue;
            remaining[i] = remaining[test.Target] = false;
            total += 2 * test.Reversals;
        }
        forced = !remaining.Contains(true);
        for (var i = 0; i < rows.Count; i++)
        {
            if (!remaining[i]) continue;
            var choices = rows[i].Where(t => remaining[t.Target]).ToArray();
            if (choices.Length == 0) return [];
            var j = choices[0].Target;
            var group = choices.Select(t => t.Target).ToHashSet();
            if (free[i].QuadraticSign != free[j].QuadraticSign)
            {
                var partners = rows[j].Where(t => remaining[t.Target]).Select(t => t.Target).ToHashSet();
                if (group.Count != partners.Count) return [];
                group.UnionWith(partners);
            }
            else
            {
                group.Add(i);
                if (group.Count % 2 != 0)
                {
                    var single = choices.FirstOrDefault(t => t.Target == i);
                    if (single == null || free[i].Block.Degree == 1 && orderFour) return [];
                    orderFour |= free[i].Block.Degree == 1;
                    total += single.Reversals;
                }
            }
            variable |= choices.Any(t => t.Target != i && t.Reversals % 2 != 0);
            foreach (var k in group) remaining[k] = false;
        }
        return variable ? [total % 2, total % 2 + 2] : [total % 4];
    }

    internal static int? Reversals(IReadOnlyList<IReadOnlyList<SpinNegationTest>> rows,
        BigInteger q, IReadOnlyList<Rational> phases)
    {
        var total = 0;
        for (var i = 0; i < rows.Count; i++)
        {
            var left = ModuloOne(phases[i] + new Rational(1, 2));
            var match = rows[i].FirstOrDefault(t =>
            {
                var right = SpinField.Conjugate(phases[t.Target], q, t.Power);
                return left == (t.Inverse ? ModuloOne(-right) : right);
            });
            if (match == null) return null;
            total += match.Reversals;
        }
        return total % 4;
    }
}
