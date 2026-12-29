using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

internal static class ProjectiveOrthogonalFixture
{
    internal sealed record Capacity(int Degree, int Sign, int Quadratic, int Required, string[] Available);
    internal sealed record Input(string Name, string[] Modulus);
    internal sealed record Variable(string Name, long Degree);
    internal sealed record Row(string[] Multiplicity, Capacity[] Capacities, string[] Counts, string[] Degree,
        string[] Offset, string[] Constant, int[] Weights, int[] Signs, Input[] Inputs);
    internal sealed record Entry(string Suffix, string Label, int Lift, int Data);
    internal sealed record Column(string Suffix, string Label, string[] Multiplicity, Capacity[] Capacities,
        string[] Counts, string Name, string[][] Representatives, string Branch, int Component, int Order,
        bool Fixed, Variable[] Inputs, string[] Centralizer, string[] Size, string[] Fiber,
        int Lift = 0, string? Orientation = null, bool Fused = false, int FullOrder = 0);
    internal sealed record Multiplier(JsonElement Argument, int Solution, string[] Constant, int[] Weights);
    internal sealed record Power(JsonElement Argument, string[] Exponent);
    internal sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers, Multiplier Multiplier);
    internal sealed record Page(int Offset, int? NextOffset, int[] Items);
    internal sealed record Point(string FieldSize, string[] Character, Dictionary<string, string> Eigenvalues,
        Dictionary<string, string> Transported, Exact Value);
    internal sealed record Pair(int Row, int Column, int[] Terms, Page[] Pages, Point[] Points);
    internal sealed record Catalog(int Rank, int Witt, int Residue, string Prefix, string[] Sizes,
        Entry[] Characters, Column[] Families, Pair[] Pairs);
    internal sealed record Fixture(string Revision, Catalog[] Catalogs, Row[] Rows, Term[] Terms);

    internal static void Check(Fixture data, int[] expected, IReadOnlyList<PGOCharacterTerm> actual)
    {
        Assert.Equal(expected.Length, actual.Count);
        foreach (var (i, b) in expected.Zip(actual))
        {
            var a = data.Terms[i];
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) GSpValueTests.Argument(x, y);
            Assert.Equal(a.Powers.Length, b.Powers.Count);
            foreach (var (x, y) in a.Powers.Zip(b.Powers))
            {
                GSpValueTests.Argument(x.Argument, y.Argument);
                Assert.Equal(Polynomial(x.Exponent), y.Exponent);
            }
            Assert.Equal(a.Multiplier.Solution, b.Multiplier.Solution);
            Assert.Equal(a.Multiplier.Weights, b.Multiplier.Weights);
            Assert.Equal(Polynomial(a.Multiplier.Constant), b.Multiplier.Constant);
            GSpValueTests.Argument(a.Multiplier.Argument, b.Multiplier.Argument);
        }
    }
}
