using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

// GOClassRecords.ts: one canonical rooted-profile key for the full class orbit (MIT).
internal static class GOProfileName
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    internal static string Create(GOProfile p, int order)
    {
        var data = new Dictionary<string, object>
        {
            ["kind"] = (p.Branch == MultiplierSquareClass.Square ? "square" : "nonsquare") + (p.Outer ? "-outer" : ""),
            ["primary"] = p.Primary.Select(b => new { degree = b.Degree, sign = b.Sign, partition = b.Partition }).ToArray(),
            ["scalarOrder"] = order
        };
        if (p.Positive != null) data["plusOne"] = Block(p.Positive);
        if (p.Negative != null) data["minusOne"] = Block(p.Negative);
        if (p.Branch == MultiplierSquareClass.Square)
        {
            if (p.Outer) data["minusDiscriminant"] = 1;
            else data["orientation"] = p.FirstOrientation.ToString().ToLowerInvariant();
        }
        else if (p.Exchanged != null) data["returnLabel"] = p.Exchanged.Labels[0];
        return JsonSerializer.Serialize(data, Json);
        static object Block(OrthogonalBlockChoice b) => b.WittSign == null ?
            new { rank = b.Rank, unipotentLabel = b.Labels[0] } :
            (object)new { rank = b.Rank, unipotentLabel = b.Labels[0], form = b.WittSign == 1 ? "split" : "nonsplit" };
    }
}
