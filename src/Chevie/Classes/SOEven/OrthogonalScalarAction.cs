using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// Isometries.ts (MIT, PROVENANCE.md). Scalar negation exchanges the two
// fixed spaces. Compare full isometry labels before choosing a proper frame.
internal static class OrthogonalScalarAction
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };

    internal static (bool Canonical, bool SelfDualFixed) Profile(SOEvenJordanClass lift) =>
        Compare(Key(lift.Positive), Key(lift.Negative));

    internal static (bool Canonical, bool SelfDualFixed) Profile(OEvenJordanClass lift) => lift switch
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

    // Multiplicity uses the full decorated spectrum in both finite images.
    // Only SO can require a subsequent proper-frame correction.
    internal static IEnumerable<(int Order, LaurentPolynomial Multiplicity)> IsometryOrbits(
        IEnumerable<SpPrimary> primary, LaurentPolynomial total, bool fixedLabels, int residue)
    {
        for (var order = 1; order <= 2; order++)
        {
            var count = TraceNegationCounts.Projective(primary, total, ReciprocalFamilySelector.OrbitCount,
                MultiplierSquareClass.Square, fixedLabels, order, residue);
            if (!count.IsZero) yield return (order, count);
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
