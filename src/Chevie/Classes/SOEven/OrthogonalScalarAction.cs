using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// Isometries.ts (MIT, PROVENANCE.md). Scalar negation exchanges the two
// fixed spaces. Compare full isometry labels before choosing a proper frame.
internal static class OrthogonalScalarAction
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };

    private static (bool Canonical, bool SelfDualFixed) Profile(SOEvenJordanClass lift) =>
        Compare(Key(lift.Positive), Key(lift.Negative));

    private static (bool Canonical, bool SelfDualFixed) Profile(OEvenJordanClass lift) => lift switch
    {
        OEvenJordanClass.Proper proper => Profile(proper.Canonical),
        OEvenJordanClass.Outer outer => Compare(Key(outer.Positive, outer.PositiveDiscriminantSign),
            Key(outer.Negative, outer.NegativeDiscriminantSign)),
        _ => throw new ArgumentException("Unknown determinant component.", nameof(lift))
    };

    private static (bool, bool) Compare(string plus, string minus)
    {
        var comparison = StringComparer.Ordinal.Compare(plus, minus);
        return (comparison <= 0, comparison == 0);
    }

    // Native ordering compares the full rational mark. An odd space
    // has a discriminant in the last position and no even Witt form.
    private static string Key(SOEvenBlock? b) => b == null ? "1" : "0" + JsonSerializer.Serialize(
        new object?[] { b.Rank, b.WittSign == 1 ? "split" : "nonsplit", b.Partition, b.Labels[0], null }, Json);

    private static string Key(SOOddBlock b, int discriminant) => "0" + JsonSerializer.Serialize(
        new object?[] { b.Rank, null, b.Partition, b.UnipotentLabel, discriminant }, Json);

    internal static IEnumerable<IsometryScalarOrbit> Orbits(OEvenJordanClass lift) =>
        Orbits(lift.Profile, Profile(lift), lift.Catalog.QMod4, orientation: null);

    internal static IEnumerable<IsometryScalarOrbit> Orbits(SOEvenJordanClass lift, int residue) =>
        Orbits(lift.Profile, Profile(lift), residue, lift.Orientation);

    // Full O admits either determinant frame. Only a proper SO lift can
    // lose a scalar stabilizer when negation reverses the frame.
    private static IEnumerable<IsometryScalarOrbit> Orbits(ReciprocalProfile profile,
        (bool Canonical, bool SelfDualFixed) fixedSpaces, int residue, SOOrientation? orientation)
    {
        if (!fixedSpaces.Canonical) yield break;
        foreach (var (full, count) in TraceNegationCounts.IsometryOrbits(profile, fixedSpaces.SelfDualFixed, residue))
        {
            var order = orientation is { } frame ? ProperOrder(frame, full, profile.Primary) : full;
            if (order != full && orientation == SOOrientation.Odd) continue;
            yield return new(profile, fixedSpaces.SelfDualFixed, full, order, count);
        }
    }

    // A scalar orbit of similitude classes has size (q−1)/s in the chosen group.
    internal static LaurentPolynomial Fiber(int scalarOrder) =>
        (LaurentPolynomial.Variable - 1) * new Rational(1, scalarOrder);

    // On a negation-stable trace set only zero can reverse an odd number
    // of pairs. A nonsplit quadratic return contributes one more reversal.
    internal static int ProperOrder(SOOrientation orientation, int fullOrder, IEnumerable<SpPrimary> primary,
        bool nonsplitReturn = false)
    {
        if (fullOrder == 1 || orientation == SOOrientation.Unique) return fullOrder;
        var reversals = primary.Sum(p => p.Degree * p.Multiplicity) + (nonsplitReturn ? 1 : 0);
        return reversals % 2 == 0 ? 2 : 1;
    }
}
