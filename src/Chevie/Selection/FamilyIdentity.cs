using System.Globalization;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// Field.ts and Selection.ts (MIT, see PROVENANCE.md).
internal sealed class FamilyIdentity(IReadOnlyDictionary<string, object> group, string series)
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    private readonly string key = "ordinary/v1/" + Component(JsonSerializer.Serialize(
        new SortedDictionary<string, object>(group.ToDictionary(p => p.Key, p => p.Value), StringComparer.Ordinal), Json));

    internal string Prefix(string side) => key + "/" + side + "/";
    internal string Id(string side, int index, string label) => Prefix(side) +
        index.ToString(CultureInfo.InvariantCulture) + "/" + Component(JsonSerializer.Serialize(new[] { series, label }, Json));

    private static string Component(string value) => Uri.EscapeDataString(value)
        .Replace("%21", "!").Replace("%27", "'").Replace("%28", "(").Replace("%29", ")").Replace("%2A", "*");
}
