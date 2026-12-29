using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpinVectorValueTests
{
    private sealed record Power(JsonElement Argument, int? Coordinate, string[] Exponent);
    private sealed record Source(string[] Coefficient, JsonElement[] Arguments, bool Minus, Power[] Powers);
    private sealed record Term(string[] Coefficient, Power[] Powers);
    private sealed record Entry(int TwicePower, Exact Coefficient);
    private sealed record Point(int FieldSize, string[] Character, string[] ClassCoordinates, int Lift, Entry[] Poly, Exact Value);
    private sealed record Columns(string? PlusOne, string? MinusOne);
    private sealed record Pair(int I, int J, string CharacterId, string ClassId, Columns? Columns, string[] Degree,
        Columns? Connected, Source[] Source, Term[] Terms, Point? Point);
    private sealed record Group(string Kind, int Dimension, int Q, int Witt, int? Quotient, Pair[] Values);
    private sealed record Fixture(string Revision, Group[] Data);
    private static readonly Fixture Oracle = Read<Fixture>("spin-vector-values.json").Single();
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Oracle.Data.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void OrderedSOContributionsAndSpinPowersAgreeBeforeAndAfterSpecialization(int index)
    {
        Assert.Equal("f8c346a041444ea5b225691394159fd2fdf32876", Oracle.Revision);
        var g = Oracle.Data[index];
        var image = (g.Kind, g.Quotient) switch
        {
            ("spin", null) => SpinImage.Spin,
            ("omega", null) => SpinImage.Omega,
            ("pomega", null) => SpinImage.ProjectiveOmega,
            ("half-spin-image", 0) => SpinImage.HalfSpinImage0,
            ("half-spin-image", 1) => SpinImage.HalfSpinImage1,
            _ => throw new InvalidDataException("Unknown finite image.")
        };
        var selector = OrdinaryCharacterSelector.Spin(g.Dimension, g.Q % 8, g.Witt, image);
        foreach (var p in g.Values)
        {
            var row = Assert.Single(selector.Page(p.I, 1).Items);
            var column = Assert.Single(selector.Classes.Page(p.J, 1).Items);
            Assert.Equal(p.CharacterId, row.Id);
            Assert.Equal(p.ClassId, column.Id);
            var label = p.Columns?.MinusOne;
            var e = selector.Expression(p.CharacterId, p.ClassId, minusOneLabel: label);
            Assert.Same(row, e.Character);
            Assert.Same(column, e.Class);
            Assert.Equal(Polynomial(p.Degree), e.Degree);
            if (p.Connected is { } connected)
            {
                Assert.Equal(connected.PlusOne, e.PlusOneLabel);
                Assert.Equal(connected.MinusOne, e.MinusOneLabel);
            }
            CheckSource(p.Source, e);
            Assert.Equal(p.Terms.Length, e.Terms.Count);
            int? start = 0;
            do
            {
                var offset = start.Value;
                var page = selector.ExpressionPage(row.Id, column.Id, offset, 3, minusOneLabel: label);
                Assert.Equal(Math.Min(3, p.Terms.Length - offset), page.Terms.Items.Count);
                foreach (var actual in page.Terms.Items)
                {
                    Assert.Same(e.Terms[offset], actual);
                    var expected = p.Terms[offset++];
                    Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
                    Assert.Equal(expected.Powers.Length, actual.Powers.Count);
                    foreach (var (power, a) in expected.Powers.Zip(actual.Powers))
                    {
                        Assert.Equal(power.Coordinate, a.Coordinate);
                        Assert.Equal(Polynomial(power.Exponent), a.Exponent);
                        GSpValueTests.Argument(power.Argument, a.Argument);
                    }
                }
                start = page.Terms.NextOffset;
                Assert.Equal(offset < p.Terms.Length ? offset : (int?)null, start);
            } while (start != null);
            if (p.Point is not { } x)
            {
                Assert.True(row.Count(g.Q).IsZero || column.Count(g.Q).IsZero);
                continue;
            }
            var point = selector.Representative(row.Id, column.Id, x.FieldSize,
                x.Character.Select(BigInteger.Parse).ToArray(), x.ClassCoordinates.Select(BigInteger.Parse).ToArray(),
                minusOneLabel: label);
            Assert.Equal(x.Lift, point.Class.Lift);
            Assert.Equal(row.Index, point.Character.Index);
            var value = selector.Specialize(point);
            Assert.Equal(point.Character.Degree, value.Degree);
            Assert.Equal(x.Value.Number(), value.Value);
            Assert.Equal(e.Terms.Count, value.Terms.Count);
            Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
            Assert.Equal(x.Poly.Select(t => t.TwicePower), value.Polynomial.Coefficients.Keys);
            foreach (var term in x.Poly) Assert.Equal(term.Coefficient.Number(), value.Polynomial[term.TwicePower]);
        }
    }

    private static void CheckSource(Source[] expected, SpinVectorExpression expression)
    {
        Assert.Equal(expected.Length, expression.SourceTerms.Count);
        foreach (var (e, a) in expected.Zip(expression.SourceTerms))
        {
            Assert.Equal(Polynomial(e.Coefficient), a.Coefficient);
            Assert.Equal(e.Minus, a.QuadraticMinusOne);
            Assert.Equal(e.Arguments.Length, a.Arguments.Count);
            foreach (var (arg, actual) in e.Arguments.Zip(a.Arguments)) GSpValueTests.Argument(arg, actual);
            Assert.Equal(e.Powers.Length, a.QuadraticPowers.Count);
            foreach (var (p, actual) in e.Powers.Zip(a.QuadraticPowers))
            {
                Assert.Equal(Polynomial(p.Exponent), actual.Exponent);
                GSpValueTests.Argument(p.Argument, actual.Argument);
            }
        }
    }
}
