using System.Numerics;
using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class GSpValueTests
{
    private sealed record Primary(int Degree, int Sign, int[] Partition);
    private sealed record Profile(Primary[] Primary, JsonElement[] SelfDual);
    private sealed record Power(JsonElement Argument, string[] Exponent);
    private sealed record Term(string[] Coefficient, JsonElement[] Arguments, Power[] Powers);
    private sealed record Point(string Q, Dictionary<string, string> Eigenvalues, string[] Exponents, string Degree, Exact Value);
    private sealed record Sample(string Name, int Rank, int QMod4, string CharacterId, string CharacterLabel,
        string Branch, string Multiplier, Profile Profile, string TypeName, string[] Degree, Term[] Terms, Point[] Points);
    private static readonly Sample[] Samples = Read<Sample>("gsp-values.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static GSpJordanClass Label(Sample sample)
    {
        var mu = sample.Multiplier switch {
            "one" => GSpMultiplier.One, "minus-one" => GSpMultiplier.MinusOne, _ => new GSpMultiplier(sample.Multiplier)
        };
        return new GSpClassCatalog(2 * sample.Rank, sample.Branch == "square" ? MultiplierSquareClass.Square :
            MultiplierSquareClass.Nonsquare, mu).ClassInfo(
                sample.Profile.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
                sample.Profile.SelfDual.Select(p => new GSpSelfDualBlock(
                    Enum.Parse<GSpRoot>(p.GetProperty("root").GetString()!, true),
                    p.GetProperty("rank").GetInt32(), p.GetProperty("unipotentLabel").GetString()!)).ToArray());
    }
    private static Dictionary<string, Rational> Marks(Point point) =>
        point.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value), StringComparer.Ordinal);

    [Theory]
    [MemberData(nameof(Cases))]
    public void ExactOrderedArgumentsCoefficientsAndMarkedValuesMatchPinnedSource(int index)
    {
        var test = Samples[index];
        var catalog = OrdinaryCharacterSelector.GSp(test.Rank, test.QMod4);
        var label = Label(test);
        Assert.Equal(test.TypeName, label.TypeName);
        var expression = catalog.Expression(test.CharacterId, label);
        Assert.Equal(test.CharacterLabel, expression.Character.Label);
        Assert.Same(label, expression.Class);
        Assert.Equal(Polynomial(test.Degree), expression.Degree);
        Assert.Equal(test.Terms.Length, expression.Terms.Count);
        for (var i = 0; i < test.Terms.Length; i++)
        {
            var expected = test.Terms[i];
            var actual = expression.Terms[i];
            Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
            Assert.Equal(expected.Arguments.Length, actual.Arguments.Count);
            for (var j = 0; j < expected.Arguments.Length; j++) Argument(expected.Arguments[j], actual.Arguments[j]);
            Assert.Equal(expected.Powers.Length, actual.Powers.Count);
            for (var j = 0; j < expected.Powers.Length; j++)
            {
                Assert.Equal(Polynomial(expected.Powers[j].Exponent), actual.Powers[j].Exponent);
                Argument(expected.Powers[j].Argument, actual.Powers[j].Argument);
            }
        }
        foreach (var point in test.Points)
        {
            var q = BigInteger.Parse(point.Q);
            var inputs = point.Exponents.Select(BigInteger.Parse).ToArray();
            expression.ValidateParameters(q, Marks(point), inputs);
            var value = expression.Specialize(q, Marks(point), inputs);
            Assert.Equal(BigInteger.Parse(point.Degree), value.Degree);
            Assert.Equal(point.Value.Number(), value.Value);
            Assert.Equal(value.Value, value.Terms.Aggregate(Cyclotomic.Zero, (sum, t) => sum + t.Contribution));
        }
    }

    internal static void Argument(JsonElement expected, CharacterArgument actual)
    {
        switch (expected.GetProperty("kind").GetString())
        {
            case "constant":
                Assert.Equal(expected.GetProperty("value").GetInt32(), Assert.IsType<CharacterArgument.Constant>(actual).Value);
                break;
            case "even-square-root":
                Argument(expected.GetProperty("value"), Assert.IsType<CharacterArgument.EvenSquareRoot>(actual).Value);
                break;
            case "eigenvalue":
                var variable = Assert.IsType<CharacterArgument.Eigenvalue>(actual);
                Assert.Equal((expected.GetProperty("name").GetString(), expected.GetProperty("degree").GetInt64()),
                    (variable.Name, variable.FieldDegree));
                break;
            case "power":
                var power = Assert.IsType<CharacterArgument.IntegerPower>(actual);
                Assert.Equal(expected.GetProperty("exponent").GetInt32(), power.Exponent);
                Argument(expected.GetProperty("value"), power.Value);
                break;
            case "frobenius":
                var frobenius = Assert.IsType<CharacterArgument.Frobenius>(actual);
                Assert.Equal(expected.GetProperty("power").GetInt32(), frobenius.Power);
                Argument(expected.GetProperty("value"), frobenius.Value);
                break;
            case "norm":
                var norm = Assert.IsType<CharacterArgument.Norm>(actual);
                Assert.Equal((expected.GetProperty("fromDegree").GetInt32(), expected.GetProperty("toDegree").GetInt32()),
                    (norm.FromDegree, norm.ToDegree));
                Argument(expected.GetProperty("value"), norm.Value);
                break;
            case "product":
                var product = Assert.IsType<CharacterArgument.Product>(actual);
                var factors = expected.GetProperty("factors").EnumerateArray().ToArray();
                Assert.Equal(factors.Length, product.Factors.Count);
                for (var i = 0; i < factors.Length; i++) Argument(factors[i], product.Factors[i]);
                break;
            default: throw new InvalidDataException("Unsupported reference argument.");
        }
    }

    [Fact]
    public void GL2CuspidalNormPhasesRespectTheMultiplierRelationOverANonprimeField()
    {
        var sample = Samples.Single(s => s.Name == "GL2-nonsquare-norm-1");
        var expression = OrdinaryCharacterSelector.GSp(1, 1).Expression(sample.CharacterId, Label(sample));
        var z = Cyclotomic.RootOfUnity(80);
        var point = sample.Points.Single();
        var expected = -(z.Pow(21) + z.Pow(29));
        Assert.Equal(expected, expression.Specialize(9, Marks(point), [1, 2]).Value);
        // theta^(q+1)=omega: shift the free generator and compensate omega.
        Assert.Equal(expected, expression.Specialize(9, Marks(point), [11, 1]).Value);
    }

    [Fact]
    public void GSp4DegenerateRowsGiveTheKnownAdjointExtensionValues()
    {
        foreach (var name in new[] { "GSp4-fork-nonsquare", "GSp4-fork-nonprime" })
        {
            var sample = Samples.Single(s => s.Name == name);
            var expression = OrdinaryCharacterSelector.GSp(2, sample.QMod4).Expression(sample.CharacterId, Label(sample));
            var q = BigInteger.Parse(sample.Points[0].Q);
            var values = sample.Points.Select(p => expression.Specialize(q, Marks(p), p.Exponents.Select(BigInteger.Parse).ToArray()).Value).ToArray();
            var first = sample.QMod4 == 3 ? q * q + 1 : -q * q - 1;
            Assert.Equal((Cyclotomic)new Rational(first), values[0]);
            Assert.Equal((Cyclotomic)new Rational(-first), values[1]);
        }
        // At q=3 these are the values ±10 of the degree-30 adjoint extensions
        // in U4(2).2 (GAP3 rows 15 and 16), as cited by the TypeScript fixture.
    }

    [Fact]
    public void UnitMultiplierUsesTheExistingNonuniformSpCharacterValue()
    {
        var sample = Samples.Single(s => s.Name == "GSp4-unit-multiplier");
        var expression = OrdinaryCharacterSelector.GSp(2, 3).Expression(sample.CharacterId, Label(sample));
        var sp = new SpJordanClass(4, [], new(1, 1, "2(11)"), new(-1, 1, "2(2)"));
        var values = UnipotentValues.SpOnClass(sp);
        var cuspidal = values.RowNames.ToList().IndexOf("(0,1,2|)");
        Assert.True(cuspidal >= 0);
        Assert.Equal((Cyclotomic)values[cuspidal].Evaluate(3), expression.Specialize(3, new Dictionary<string, Rational>(), [0]).Value);
    }

    [Fact]
    public void LargeExtensionSizesRemainIndependentOfTheReducedConductor()
    {
        var sample = Samples.Single(s => s.Name == "GL2-nonsquare-norm-1");
        var catalog = OrdinaryCharacterSelector.GSp(1, 1);
        var label = catalog.ClassCatalog().ClassInfo([], new GSpSelfDualBlock(GSpRoot.Plus, 1, "11"));
        var expression = catalog.Expression(sample.CharacterId, label);
        var q = BigInteger.Pow(3, 100);
        var point = new Dictionary<string, Rational> { ["mu"] = new(1, 2), ["rho"] = new(1, 4) };
        var value = expression.Specialize(q, point, [1, 2]);
        // A cuspidal GL(2,q) row at the scalar i has value (q−1)i.
        Assert.Equal(q - 1, value.Degree);
        Assert.Equal((Cyclotomic)new Rational(q - 1) * Cyclotomic.RootOfUnity(4), value.Value);
    }

    [Fact]
    public void ZeroValuesStillValidateTheClassAndCharacterDomains()
    {
        var test = Samples.Single(s => s.Name == "GL2-nonsquare-norm-4");
        var expression = OrdinaryCharacterSelector.GSp(1, 1).Expression(test.CharacterId, Label(test));
        Assert.Empty(expression.Terms);
        var point = test.Points.Single();
        var marks = Marks(point);
        Assert.Equal(Cyclotomic.Zero, expression.Specialize(9, marks, [0]).Value);
        marks["mu"] = new(1, 3);
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, marks, [0]));
    }

    [Fact]
    public void ClassConditionsNamesScopesAndTermBudgetsAreCheckedExplicitly()
    {
        var sample = Samples.Single(s => s.Name == "GL2-nonsquare-norm-1");
        var catalog = OrdinaryCharacterSelector.GSp(1, 1);
        var expression = catalog.Expression(sample.CharacterId, Label(sample));
        var point = sample.Points.Single();
        var marks = Marks(point);
        marks["x1"] = new(1, 8);
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, marks, [1, 2]));
        var wrongCase = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) {
            ["MU"] = new(1, 8), ["x1"] = new(1, 80)
        };
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, wrongCase, [1, 2]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(9, Marks(point), [5, 2]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(1, 3).Expression(sample.CharacterId, Label(sample)));
        Assert.Throws<ArgumentException>(() => catalog.Expression(sample.CharacterId, new GSpClassCatalog(4).ClassTypes.First()));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.Expression(sample.CharacterId, Label(sample), 0));
        Assert.Throws<InvalidOperationException>(() => catalog.Expression(sample.CharacterId, Label(sample), 1));
    }
}
