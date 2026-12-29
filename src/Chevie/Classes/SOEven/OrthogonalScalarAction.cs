using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// Isometries.ts (MIT, PROVENANCE.md). Scalar negation exchanges the two
// fixed spaces. Compare full isometry labels before choosing a proper frame.
internal static class OrthogonalScalarAction
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };

    internal static (bool Canonical, bool SelfDualFixed) Profile(SOEvenJordanClass lift)
    {
        var comparison = StringComparer.Ordinal.Compare(Key(lift.Positive), Key(lift.Negative));
        return (comparison <= 0, comparison == 0);

        // The last coordinate is the discriminant of an odd fixed space.
        // Both fixed spaces in proper even SO have even dimension.
        static string Key(SOEvenBlock? b) => b == null ? "1" : "0" + JsonSerializer.Serialize(
            new object?[] { b.Rank, b.WittSign == 1 ? "split" : "nonsplit", b.Partition, b.Labels[0], null }, Json);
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
