using System.Numerics;

namespace Chevie.Tests;

public class PGOIndependentTests
{
    [Theory]
    [InlineData(3, 1)] [InlineData(5, 1)] [InlineData(9, 1)] [InlineData(27, 1)]
    [InlineData(3, -1)] [InlineData(5, -1)] [InlineData(9, -1)] [InlineData(27, -1)]
    public void FourSpaceInventoriesMatchWreathAndFieldInvolutionModels(int q, int witt)
    {
        var catalog = OrdinaryCharacterSelector.PGOEven(2, witt, q % 4);
        var actual = new Dictionary<BigInteger, BigInteger>();
        foreach (var row in catalog.Characters(limit: 100).Items)
        {
            var count = catalog.Multiplicity(row.Id, q);
            if (count.IsZero) continue;
            var degree = row.Degree.Evaluate(q);
            Assert.True(degree.IsInteger);
            actual[degree.Numerator] = actual.GetValueOrDefault(degree.Numerator) + count;
        }
        Assert.Equal(FourSpaceDegrees(q, witt).OrderBy(p => p.Key), actual.OrderBy(p => p.Key));
        var t = LaurentPolynomial.Variable;
        var expected = (t.Pow(2) + (witt == 1 ? 7 : 3) * t + (witt == 1 ? 10 : 8)) * new Rational(1, 2);
        Assert.Equal(expected, catalog.ClassCatalog().ClassCountFormula);
        Assert.Equal(expected.Evaluate(q).Numerator, catalog.ClassCount(q));
        var order = 2 * t.Pow(2) * (t.Pow(2) - 1) * (t.Pow(2) - witt);
        Assert.Equal(order, catalog.GroupOrder);

        // The multiplier square class and relative determinant are independent signs.
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
            foreach (var sign in new[] { 1, -1 })
            {
                var subset = catalog.ClassCatalog(branch, sign);
                var mass = LaurentPolynomial.Zero;
                foreach (var f in subset.ClassTypes)
                {
                    Assert.Same(f, catalog.Class(f.Id));
                    Assert.Equal((branch, sign), (f.Class.MultiplierSquareClass, f.Class.DeterminantSign));
                    mass += f.Multiplicity * f.Class.ClassSize;
                }
                Assert.Equal(order * new Rational(1, 4), mass);
            }
    }

    private static Dictionary<BigInteger, BigInteger> FourSpaceDegrees(int q, int witt)
    {
        var counts = new Dictionary<BigInteger, BigInteger>();
        void Add(int d, int n)
        {
            if (n > 0) counts[d] = counts.GetValueOrDefault(d) + n;
        }
        if (witt == 1)
        {
            // PGL2(q) wr S2. Each diagonal tensor has two extensions. Off the
            // diagonal there is one induced row per unordered pair.
            var degrees = new[] { 1, 1, q, q }.Concat(Enumerable.Repeat(q + 1, (q - 3) / 2))
                .Concat(Enumerable.Repeat(q - 1, (q - 1) / 2)).ToArray();
            for (var i = 0; i < degrees.Length; i++)
            {
                Add(degrees[i] * degrees[i], 2);
                for (var j = 0; j < i; j++) Add(2 * degrees[i] * degrees[j], 1);
            }
        }
        else
        {
            // PGL2(q²) extended by q-Frobenius. On either torus a parameter
            // modulo inversion is fixed just when qk = ±k modulo its order.
            var field = q * q;
            Add(1, 4); Add(field, 4);
            foreach (var sign in new[] { 1, -1 })
            {
                var period = field - sign;
                var fixedRows = Enumerable.Range(1, period / 2 - 1)
                    .Count(k => (q - 1) * k % period == 0 || (q + 1) * k % period == 0);
                Add(field + sign, 2 * fixedRows);
                Add(2 * (field + sign), (period / 2 - 1 - fixedRows) / 2);
            }
        }
        return counts;
    }

    [Fact]
    public void ScalarOrdersAndFusedTensorAxesStayOnTheirMarkedStrata()
    {
        var catalog = new PGOClassCatalog(4);
        var vector = new GOClassCatalog(4);
        var even = catalog.ClassInfo(vector.ClassInfo(new SOEvenJordanClass(4, 1, [], new SOEvenBlock(2, 1, "11,2"))));
        var odd = catalog.ClassInfo(vector.ClassInfo(new SOEvenJordanClass(4, 1, [],
            new SOEvenBlock(2, 1, "2,11"), orientation: SOOrientation.Odd)));
        Assert.Equal(even.Lift.TypeName, odd.Lift.TypeName);
        Assert.Equal(new[] { "11,2", "2,11" }, even.Representatives.SelectMany(x => x).Where(x => x.Length > 0));
        Assert.Equal(LaurentPolynomial.One, even.ClassMultiplicity);
        Assert.Equal(LaurentPolynomial.Variable - 1, even.ScalarFiber);
        var scalarTwo = catalog.ClassInfo(vector.ClassInfo([new SpPrimary(1, 1, 1, 1)], null, null, 2));
        var turns = new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0, ["x1"] = new(1, 4) };
        scalarTwo.ValidateRepresentative(9, turns);
        Assert.Equal(scalarTwo.Lift.ClassSize, 2 * scalarTwo.ClassSize);
        turns["x1"] = new(1, 8);
        Assert.Throws<ArgumentException>(() => scalarTwo.ValidateRepresentative(9, turns));
        Assert.Throws<ArgumentException>(() => new PGOClassCatalog(4, -1).ClassInfo(even.Lift));
        Assert.Throws<ArgumentException>(() => new PGOClassCatalog(4, semisimpleOnly: true).ClassInfo(odd.Lift));
        Assert.Throws<ArgumentException>(() => new PGOClassCatalog(4, determinantSign: -1).Class(catalog.ClassTypes.First().Id));
    }

    [Theory]
    [InlineData(1)] [InlineData(-1)]
    public void ReflectionTraceAndTheTwoIndependentQuotientSignsSurviveScalarDescent(int witt)
    {
        var s = OrdinaryCharacterSelector.PGOEven(2, witt);
        var rows = s.Characters(limit: 100).Items;
        var reflection = s.Classes(limit: 100).Items.Single(c =>
            c.Class.Lift.RationalMarks[0] is GOClassMark.SquareOuter { Positive.UnipotentLabel: "1", Negative.UnipotentLabel: "11" });
        var huge = BigInteger.Pow(3, 100);
        var turns = new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 };
        foreach (var sign in new[] { GOExtension.Positive, GOExtension.Negative })
        {
            // On the split tensor square the trace of the swap is q. The
            // nonsplit Frobenius trace on the Steinberg row has the same size.
            var steinberg = rows.Single(r => r.Lift.Orthogonal.Positive?.Rank == 2 &&
                r.Degree == LaurentPolynomial.Variable.Pow(2) && r.Lift.Connected.Extension == GSOExtension.Marked &&
                r.Lift.Extension == sign);
            var value = s.Specialize(steinberg.Id, reflection.Id, huge, turns, []);
            Assert.Equal(huge * huge, value.Degree);
            Assert.Equal(new Cyclotomic(1, [new Rational((int)sign * huge)]), value.Value);
        }
        var linear = rows.Where(r => r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(4, linear.Length);
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
            foreach (var component in new[] { 1, -1 })
            {
                var c = s.ClassCatalog(branch, component).ClassTypes.First(x =>
                    x.Class.Lift.Primary.Count == 0 || (branch == MultiplierSquareClass.Nonsquare && component == -1 &&
                    x.Class.Lift.Primary is [{ Degree: 1, Sign: 1 }] && x.Class.ScalarOrder == 1));
                var ns = branch == MultiplierSquareClass.Nonsquare;
                turns["mu"] = ns ? new Rational(1, 8) : 0;
                turns["c"] = ns ? new Rational(1, 16) : 0;
                if (c.Class.Lift.Primary.Count != 0) turns["x1"] = 0;
                foreach (var r in linear)
                {
                    var expected = ns && r.Lift.Connected.Extension == GSOExtension.QuadraticTwist ? -1 : 1;
                    if (component == -1 && r.Lift.Extension == GOExtension.Negative) expected *= -1;
                    Assert.Equal<Cyclotomic>(expected, s.Specialize(r.Id, c.Id, 9, turns, []).Value);
                }
                turns.Remove("x1");
            }
    }

    [Theory]
    [InlineData(1)] [InlineData(-1)]
    public void UnitaryPeriodTransportsTheQuadraticChoiceOnANonsquareLift(int witt)
    {
        var p = OrdinaryCharacterSelector.PGOEven(2, witt);
        var rows = p.Characters(limit: 100).Items.Where(r =>
            r.Lift.Orthogonal.Positive?.Rank == 1 && r.Lift.Extension == GOExtension.Positive &&
            r.Orbits is [{ Sign: -1, Degree: 1 }] && r.QuadraticSigns[0] == 1).ToArray();
        var first = rows.Single(r => r.Lift.Connected.Extension == GSOExtension.Marked);
        var twist = rows.Single(r => r.Lift.Connected.Extension == GSOExtension.QuadraticTwist);
        var c = p.ClassCatalog(MultiplierSquareClass.Nonsquare, -1).ClassTypes.Single(c =>
            c.Class.ScalarOrder == 1 && c.Class.Lift.Primary is [{ Sign: -1 }]);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16), ["x1"] = new(1, 80) };

        // The two trace terms are x²/mu and its inverse. Adding a unitary
        // period changes omega by −5, leaving the quadratic multiplier twist.
        var z = Cyclotomic.RootOfUnity(10);
        var expected = z + z.Conjugate();
        Assert.Equal((BigInteger)(-1), p.MultiplierExponent(first.Id, 9, [2]));
        Assert.Equal((BigInteger)(-6), p.MultiplierExponent(first.Id, 9, [12]));
        Assert.Equal(expected, p.Specialize(first.Id, c.Id, 9, turns, [2]).Value);
        Assert.Equal(-expected, p.Specialize(first.Id, c.Id, 9, turns, [12]).Value);
        Assert.Equal(expected, p.Specialize(twist.Id, c.Id, 9, turns, [12]).Value);
        var go = OrdinaryCharacterSelector.GOEven(2, witt);
        var alternative = go.Representative(first.Lift.Id, c.Lift.Id, 9, turns, [2, 3]);
        Assert.Equal(-expected, p.SpecializeLift(alternative).Value);
        var nontrivial = go.Representative(first.Lift.Id, c.Lift.Id, 9, turns, [1, 0]);
        Assert.Throws<ArgumentException>(() => p.SpecializeLift(nontrivial));
        Assert.Throws<InvalidOperationException>(() => p.ExpressionPage(first.Id, c.Id, limit: 1, maximumTerms: 1));
    }

    [Fact]
    public void CoupledStartsAndScalarCongruenceAreCheckedEvenOnZeroOuterTraces()
    {
        var p = OrdinaryCharacterSelector.PGOEven(2);
        var go = OrdinaryCharacterSelector.GOEven(2);
        var row = p.Characters(limit: 100).Items.First(r =>
            r.Lift.Orbits is [{ Sign: -1, Degree: 1, Partition.Count: 2 }] && r.QuadraticSigns[0] == -1);
        var c = p.ClassCatalog(MultiplierSquareClass.Nonsquare, -1).ClassTypes.First(f =>
            f.Class.Lift.Primary is [{ Sign: 1, Degree: 1 }] && f.Class.ScalarOrder == 1);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16), ["x1"] = 0 };
        Assert.Empty(p.Expression(row.Id, c.Id).Terms);
        Assert.Equal((BigInteger)(-1), p.MultiplierExponent(row.Id, 9, [1]));
        Assert.Equal((BigInteger)9, p.MultiplierExponent(row.Id, 9, [-9]));
        Assert.Equal(Cyclotomic.Zero, p.Specialize(row.Id, c.Id, 9, turns, [-9]).Value);
        Assert.Throws<ArgumentException>(() => p.Specialize(row.Id, c.Id, 9, turns, [2]));
        Assert.Throws<ArgumentException>(() => p.Specialize(row.Id, c.Id, 9, turns, [5]));
        Assert.Throws<ArgumentException>(() => p.Specialize(row.Id, c.Id, 9, turns, [1, -1]));
        var invalid = go.Representative(row.Lift.Id, c.Lift.Id, 9, turns, [1, 0]);
        Assert.Equal(Cyclotomic.Zero, go.Specialize(invalid).Value);
        Assert.Throws<ArgumentException>(() => p.SpecializeLift(invalid));
        var otherSolution = go.Representative(row.Lift.Id, c.Lift.Id, 9, turns, [1, 3]);
        Assert.Equal(Cyclotomic.Zero, p.SpecializeLift(otherSolution).Value);
        turns["c"] = 0;
        Assert.Throws<ArgumentException>(() => p.Specialize(row.Id, c.Id, 9, turns, [1]));
    }

    [Fact]
    public void CountingAndMarkedCharacteristicBoundsAreIndependent()
    {
        var s = OrdinaryCharacterSelector.PGOEven(2, qMod4: 3);
        var q = (BigInteger.One << 61) - 1;
        Assert.True(s.Admits(q));
        Assert.Equal((q + 2) * (q + 5) / 2, s.CharacterCount(q));
        Assert.Equal(s.CharacterCount(q), s.ClassCount(q));
        var linear = s.Characters(limit: 100).Items.First(r => r.Degree == LaurentPolynomial.One);
        Assert.Throws<ArgumentOutOfRangeException>(() => s.MultiplierExponent(linear.Id, q, []));
    }

    [Fact]
    public void PagingAndReplayRequireTheOriginalCatalogFrame()
    {
        var s = OrdinaryCharacterSelector.PGOEven(2);
        var row = s.Characters().Items.Single(r =>
            r.Orbits is [{ Sign: 1, Degree: 1 }, { Sign: 1, Degree: 1 }] &&
            r.QuadraticSigns is [-1, -1] && r.Lift.Connected.Extension == GSOExtension.Marked);
        var c = s.Classes(limit: 100).Items.Single(c => c.Class.Lift is
            { IsSemisimple: true, RationalMarks: [GOClassMark.Square { Positive.Rank: 2 }] });
        var turns = new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 };
        var point = s.Representative(row.Id, c.Id, 9, turns, [1, 3]);
        Assert.Throws<ArgumentException>(() => s.MultiplierExponent(row.Id, 9, [1, 7]));
        Assert.Throws<ArgumentException>(() => s.Character(row.Lift.Id));
        Assert.Throws<ArgumentException>(() => s.Class(row.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGOEven(2, -1).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGOEven(2, 1, 3).Specialize(point));
        Assert.Throws<NotSupportedException>(() => ((IList<BigInteger>)point.Exponents).Clear());
        Assert.Throws<ArgumentOutOfRangeException>(() => s.ExpressionPage(row.Id, c.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => s.Expression(row.Id, c.Id, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.PGOEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PGOClassCatalog(2));
    }
}
