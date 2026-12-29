using static Chevie.Tests.SOEvenTermFixture;
using static Chevie.Tests.SymbolicFixture;
using Capacity = Chevie.Tests.ProjectiveOrthogonalFixture.Capacity;
using Input = Chevie.Tests.ProjectiveOrthogonalFixture.Input;

namespace Chevie.Tests;

internal static class IsometryImageFixture
{
    internal sealed record Data(string[] Multiplicity, string[] Counts, Capacity[] Capacities,
        string[]? Degree, int[]? Signs, int[]? Weights, string[]? Offset, Input[]? Inputs, string[]? Centralizer);
    internal sealed record Row(string Suffix, string Label, int Lift, int Data);
    internal sealed record Column(string Suffix, string Label, int Lift, int Data, int Opposite, bool Fixed,
        int Order, int FullOrder, bool Fused, string? Orientation, string[][]? Representatives, string[] Inputs,
        int Component = 1, int? Alpha = null, int? Beta = null);
    internal sealed record Page(int Offset, int? NextOffset, int[] Items);
    internal sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, Exact Value);
    internal sealed record Pair(int Row, int Column, int[] Terms, Page[] Pages, Point[] Points);
    internal sealed record Catalog(int Rank, int Witt, int Residue, string Prefix, string[] Sizes,
        Row[] Characters, Column[] Classes, Pair[] Pairs);
    internal sealed record Fixture(string Revision, Catalog[] Catalogs, Data[] Data, Term[] Atoms);
}
