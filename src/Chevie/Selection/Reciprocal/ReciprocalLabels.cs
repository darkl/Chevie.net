using System.Globalization;

namespace Chevie;

// Shared comma-separated labels of the native GSp/PSp/PGSp catalog protocol.
internal static class ReciprocalLabels
{
    internal static string Symbol(ReciprocalSymbol symbol) =>
        "(" + Numbers(symbol.Upper) + " | " + Numbers(symbol.Lower) + ")";

    internal static string Primary(int degree, int sign, IEnumerable<int> partition) =>
        FormattableString.Invariant($"{(sign == 1 ? "+" : "−")}{degree}[{Numbers(partition)}]");

    private static string Numbers(IEnumerable<int> values) =>
        string.Join(',', values.Select(x => x.ToString(CultureInfo.InvariantCulture)));
}
