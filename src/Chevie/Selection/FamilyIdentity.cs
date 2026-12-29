using System.Globalization;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// Field.ts and Selection.ts (MIT, see PROVENANCE.md).
internal sealed class FamilyIdentity
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    private readonly string rowPrefix;
    private readonly string columnPrefix;
    private readonly string series;

    internal FamilyIdentity(IReadOnlyDictionary<string, object> group, string series)
    {
        var sorted = new SortedDictionary<string, object>(StringComparer.Ordinal);
        foreach (var entry in group) sorted.Add(entry.Key, entry.Value);
        var key = "ordinary/v1/" + Component(JsonSerializer.Serialize(sorted, Json));
        rowPrefix = key + "/character/";
        columnPrefix = key + "/class/";
        this.series = series;
    }

    // The odd-field orthogonal names share this descriptor; their series remain distinct.
    internal static FamilyIdentity OddOrthogonal(string series, int dimension, int wittSign, int qMod4) =>
        new(new Dictionary<string, object>
        {
            ["kind"] = "orthogonal",
            ["group"] = series,
            ["dimension"] = dimension,
            ["form"] = wittSign == 1 ? "split" : "nonsplit",
            ["characteristic"] = 0,
            ["qMod4"] = qMod4
        }, series);

    internal string Prefix(string side) => side switch
    {
        "character" => rowPrefix,
        "class" => columnPrefix,
        _ => throw new ArgumentException("Unknown family side.", nameof(side))
    };
    internal string Id(string side, int index, string label) => Id(side, index, label, series);
    internal string Id(string side, int index, string label, string familySeries) =>
        Prefix(side) + Suffix(index, label, familySeries);
    internal string Suffix(int index, string label) => Suffix(index, label, series);
    private static string Suffix(int index, string label, string series) => index.ToString(CultureInfo.InvariantCulture) + "/" +
        Component(JsonSerializer.Serialize(new[] { series, label }, Json));

    private static string Component(string value) => Uri.EscapeDataString(value)
        .Replace("%21", "!").Replace("%27", "'").Replace("%28", "(").Replace("%29", ")").Replace("%2A", "*");
}
