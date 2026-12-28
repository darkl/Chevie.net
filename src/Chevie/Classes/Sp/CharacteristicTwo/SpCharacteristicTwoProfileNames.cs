using System.Text.Json;

namespace Chevie;

// Native profile property order is part of replay and marked-point scope.
// Encode the two presentations from the same typed primary/rooted records.
internal static class SpCharacteristicTwoProfileNames
{
    private static readonly JsonSerializerOptions Json = new() { PropertyNamingPolicy = JsonNamingPolicy.CamelCase };
    private readonly record struct Primary(int Degree, int Sign, IReadOnlyList<int> Partition);
    private readonly record struct Rooted(string Root, int Rank, string UnipotentLabel);
    private sealed record Profile(Primary[] Primary, Rooted[] SelfDual);
    private sealed record AdjointProfile(Primary[] Primary, Rooted[] SelfDual, string MultiplierSquareClass, int ScalarOrder);

    private static Profile Data(IEnumerable<SpPrimary> primary, SpCharacteristicTwoBlock? selfDual) =>
        new(primary.Select(p => new Primary(p.Degree, p.Sign, p.Partition)).ToArray(),
            selfDual is { } b ? [new("unique", b.Rank, b.UnipotentLabel)] : []);

    internal static string Isometry(IEnumerable<SpPrimary> primary, SpCharacteristicTwoBlock? selfDual) =>
        "square|" + JsonSerializer.Serialize(Data(primary, selfDual), Json);

    internal static string Adjoint(SpCharacteristicTwoJordanClass label)
    {
        var profile = Data(label.Primary.Select(p => p.Block), label.SelfDual);
        return JsonSerializer.Serialize(new AdjointProfile(profile.Primary, profile.SelfDual, "square", 1), Json);
    }
}
