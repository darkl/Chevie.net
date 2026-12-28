using System.Globalization;
using System.Numerics;

namespace Chevie.Tests;

public class GOClassIndependentTests
{
    [Theory]
    [InlineData(3, 1)]
    [InlineData(5, 1)]
    [InlineData(9, 1)]
    [InlineData(27, 1)]
    [InlineData(3, -1)]
    [InlineData(5, -1)]
    [InlineData(9, -1)]
    [InlineData(27, -1)]
    public void PlanesMatchIndependentTorusNormalizersAtEveryMultiplierAndDeterminant(int q, int witt)
    {
        // GO2+ = (C_(q-1) x C_(q-1)) semidirect swap.
        // GO2- = C_(q²-1) semidirect q-Frobenius.
        // Enumerate only the cyclic labels of one fixed norm fibre.
        var period = q - 1;
        var torus = witt == 1 ? period * period : q * q - 1;
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
        {
            var norm = branch == MultiplierSquareClass.Square ? 0 : 1;
            var expected = new Dictionary<(BigInteger Centralizer, BigInteger Size), BigInteger>();
            var seen = new HashSet<int>();
            var modulus = witt == 1 ? period : torus;
            for (var a = 0; a < modulus; a++)
            {
                if (witt == -1 && a % period != norm) continue;
                if (!seen.Add(a)) continue;
                var b = witt == 1 ? (norm - a + period) % period : q * a % torus;
                seen.Add(b);
                var size = a == b ? 1 : 2;
                var key = ((BigInteger)(2 * torus / size), (BigInteger)size);
                expected[key] = expected.GetValueOrDefault(key) + 1;
            }
            var proper = new GOClassCatalog(2, witt, branch, q % 4, determinantSign: 1);
            Assert.Equal(new BigInteger(2 * torus), proper.GroupOrder.Evaluate(q).Numerator);
            var actual = Inventory(proper, q);
            Assert.Equal(expected.OrderBy(p => p.Key), actual.OrderBy(p => p.Key));
            var outer = new GOClassCatalog(2, witt, branch, q % 4, determinantSign: -1);
            var entry = Assert.Single(Inventory(outer, q));
            Assert.Equal(((BigInteger)(2 * period), (BigInteger)(torus / period)), entry.Key);
            Assert.Equal(BigInteger.One, entry.Value);
            Assert.Equal(outer.ClassCountFormula, new GOClassCatalog(2, witt, branch, q % 4,
                determinantSign: -1, semisimpleOnly: true).ClassCountFormula);
        }
        var total = new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare }
            .Aggregate(BigInteger.Zero, (sum, b) => sum + new GOClassCatalog(2, witt, b, q % 4).MultiplierBranchClassCount(q));
        Assert.Equal(new BigInteger(period * (q + (witt == 1 ? 2 : 4)) / 2), total);
    }

    [Theory]
    [InlineData(1, 1)]
    [InlineData(-1, 1)]
    [InlineData(1, 3)]
    [InlineData(-1, 3)]
    public void FourSpaceCountsAgreeWithTensorAndHermitianComponentInventories(int witt, int residue)
    {
        // The tensor and Hermitian models give q+2 improper classes on each
        // square multiplier and q on each nonsquare multiplier.
        var q = LaurentPolynomial.Variable;
        var square = new GOClassCatalog(4, witt, MultiplierSquareClass.Square, residue);
        var nonsquare = new GOClassCatalog(4, witt, MultiplierSquareClass.Nonsquare, residue);
        Assert.Equal(q + 2, new GOClassCatalog(4, witt, MultiplierSquareClass.Square, residue, -1).ClassCountFormula);
        Assert.Equal(q, new GOClassCatalog(4, witt, MultiplierSquareClass.Nonsquare, residue, -1).ClassCountFormula);
        var expected = (q - 1) * (q.Pow(2) + (witt == 1 ? 5 : 3) * q + 5) * new Rational(1, 2);
        Assert.Equal(expected, (square.ClassCountFormula + nonsquare.ClassCountFormula) * (q - 1) * new Rational(1, 2));
        foreach (var field in residue == 1 ? new[] { 5, 9, 25 } : new[] { 3, 7, 27 })
            Assert.Equal(expected.Evaluate(field).Numerator,
                square.MultiplierBranchClassCount(field) + nonsquare.MultiplierBranchClassCount(field));
    }

    [Fact]
    public void FullGOFusesVeryEvenAxesWhileGSOAndItsOrderedClassesRemainDistinct()
    {
        var a = new SOEvenJordanClass(4, 1, [], new(2, 1, "11,2"));
        var b = new SOEvenJordanClass(4, 1, [], new(2, 1, "2,11"));
        var go = new GOClassCatalog(4);
        var first = go.ClassInfo(a); var second = go.ClassInfo(b);
        Assert.Equal(first.TypeName, second.TypeName);
        var mark = Assert.IsType<GOClassMark.Square>(Assert.Single(first.RationalMarks));
        Assert.Equal(new[] { "11,2", "2,11" }, mark.Positive!.Labels);
        Assert.Equal(new[] { SOOrientation.Even, SOOrientation.Odd }, mark.Orientations);
        Assert.Equal(new[] { "11,2", "2,11" }, first.Representatives.Select(t => t.Single()));
        var gso = new GSOClassCatalog(4);
        var left = gso.ClassInfo(a); var right = gso.ClassInfo(b);
        Assert.NotEqual(left.TypeName, right.TypeName);
        Assert.Equal(2 * left.ClassSize, first.ClassSize);
        Assert.Equal(2 * right.ClassSize, first.ClassSize);
        Assert.Throws<NotSupportedException>(() => ((IList<SOOrientation>)mark.Orientations)[0] = SOOrientation.Unique);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)mark.Positive.Partition)[0] = 3);
        var native = go.ClassTypes.First(f => f.Class.TypeName == first.TypeName);
        Assert.Throws<ArgumentException>(() => go.Class(new GSOClassCatalog(4).Classes(limit: 1).Items[0].Id));
        Assert.Equal(native.Id, new GOClassCatalog(4).Class(native.Id).Id);
    }

    [Theory]
    [InlineData(5, 1)]
    [InlineData(9, -1)]
    [InlineData(7, 1)]
    [InlineData(27, -1)]
    public void OuterOddDiscriminantsAndTraceZeroExistenceFollowTheFieldResidue(int q, int witt)
    {
        var branch = new GOClassCatalog(4, witt, MultiplierSquareClass.Square, q % 4, -1);
        var line = new SOOddBlock(0, "1");
        foreach (var sign in new[] { 1, -1 })
        {
            var label = branch.ClassInfo([new(1, sign, 1)], line, line, scalarOrder: 2);
            Assert.True(label.SelfDualFixed);
            var beta = label.RationalMarks.Cast<GOClassMark.SquareOuter>().ToArray();
            Assert.Equal(new[] { 1, -1 }, beta.Select(b => b.NegativeDiscriminantSign));
            Assert.Equal(beta.Select(b => (2 - q % 4) * witt * sign * b.NegativeDiscriminantSign),
                beta.Select(b => b.PositiveDiscriminantSign));
            Assert.Equal(label.TypeName, branch.ClassInfo([new(1, sign, 1)], line, line, -1, 2).TypeName);
            // A trace-zero pair has h²=-1: order four divides q-sign.
            Assert.Equal(new BigInteger((q - sign) % 4 == 0 ? 1 : 0), label.Multiplicity(q));
            if (label.ClassExists(q))
            {
                var values = new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0, ["x1"] = new(1, 4) };
                label.ValidateRepresentative(q, values);
                var notFixed = branch.ClassInfo([new(1, sign, 1)], line, line);
                Assert.Throws<ArgumentException>(() => notFixed.ValidateRepresentative(q, values));
            }
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void QuadraticOddReturnUsesTheConnectedA1CentralizerAtNine(int witt)
    {
        var catalog = new GOClassCatalog(6, witt, MultiplierSquareClass.Nonsquare);
        var label = catalog.ClassInfo([], new SOOddBlock(1, "2"), scalarOrder: 2);
        var mark = Assert.IsType<GOClassMark.NonsquareOuter>(Assert.Single(label.RationalMarks));
        Assert.Equal(new[] { 3 }, mark.Exchanged.Partition);
        Assert.Equal(new[] { "2" }, mark.Exchanged.Labels);
        Assert.Equal(-1, label.DeterminantSign);
        Assert.Null(label.Orientation);
        Assert.False(label.IsSemisimple);
        var q = LaurentPolynomial.Variable;
        // The regular unipotent centralizer in SO3(q²) = PGL2(q²) has q² points.
        Assert.Equal(2 * (q - 1) * q.Pow(2), label.CentralizerOrder);
        Assert.Equal(BigInteger.One, label.Multiplicity(9));
        label.ValidateRepresentative(9, new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16) });
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(6, witt, MultiplierSquareClass.Nonsquare,
            semisimpleOnly: true).ClassInfo([], mark.Exchanged, 2));
    }

    [Fact]
    public void RootChangesAndFiltersRetainNativeIdsAndRejectWrongScopes()
    {
        var square = new GOClassCatalog(4);
        var nonsemisimple = square.ClassTypes.First(f => !f.Class.IsSemisimple);
        var first = square.Classes(limit: 1).Items.Single();
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(4, multiplierSquareClass: MultiplierSquareClass.Nonsquare).Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(4, -1).Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(4, qMod4: 3).Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(4, determinantSign: -1).Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GOClassCatalog(4, semisimpleOnly: true).Class(nonsemisimple.Id));
        Assert.Throws<ArgumentException>(() => square.Class(first.Id + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.Classes(-1));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.Classes(limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(3));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(15));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(8));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOClassCatalog(0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOClassCatalog(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOClassCatalog(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOClassCatalog(4, qMod4: 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GOClassCatalog(4, determinantSign: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOOddBlock(-1, "1"));
        Assert.Throws<ArgumentException>(() => new SOOddBlock(1, "bad"));
        var line = new SOOddBlock(0, "1");
        Assert.Throws<ArgumentException>(() => square.ClassInfo([], line, line));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassInfo([new(1, 1, 1)], line, line, 0));
        Assert.Throws<ArgumentException>(() => square.ClassInfo([], new SOOddBlock(1, "11")));
        var identity = square.ClassInfo([], new SOEvenBlock(2, 1, "11,11"), null);
        var impossible = square.ClassInfo([], new SOEvenBlock(2, 1, "11,11"), null, 2);
        Assert.False(impossible.ClassExists(9));
        Assert.Throws<ArgumentException>(() => impossible.ValidateRepresentative(9,
            new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 }));
        var huge = BigInteger.Pow(3, 100);
        identity.ValidateRepresentative(huge, new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 });
        identity.ValidateRepresentative(huge, new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = new(1, 2) });
        Assert.True(square.ClassCount(huge) > long.MaxValue);
        var prime = (BigInteger.One << 61) - 1;
        var largeCharacteristic = new GOClassCatalog(4, qMod4: 3);
        Assert.True(largeCharacteristic.ClassCount(prime) > long.MaxValue);
        var marked = largeCharacteristic.ClassInfo([], new SOEvenBlock(2, 1, "11,11"), null);
        Assert.Throws<ArgumentOutOfRangeException>(() => marked.ValidateRepresentative(prime,
            new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 }));
        Assert.Single(new GOClassCatalog(40).Classes(limit: 1).Items);
        var culture = CultureInfo.CurrentCulture;
        try
        {
            var expected = new GOClassCatalog(4, determinantSign: -1).Classes(limit: 4).Items.Select(c => c.Id).ToArray();
            CultureInfo.CurrentCulture = CultureInfo.GetCultureInfo("ar-SA");
            Assert.Equal(expected, new GOClassCatalog(4, determinantSign: -1).Classes(limit: 4).Items.Select(c => c.Id));
        }
        finally { CultureInfo.CurrentCulture = culture; }
    }

    private static Dictionary<(BigInteger Centralizer, BigInteger Size), BigInteger> Inventory(GOClassCatalog catalog, int q)
    {
        var result = new Dictionary<(BigInteger, BigInteger), BigInteger>();
        foreach (var (family, count) in catalog.Specialize(q))
        {
            var centralizer = family.Class.CentralizerOrder.Evaluate(q);
            var size = family.Class.ClassSize.Evaluate(q);
            Assert.True(centralizer.IsInteger); Assert.True(size.IsInteger);
            var key = (centralizer.Numerator, size.Numerator);
            result[key] = result.GetValueOrDefault(key) + count;
        }
        return result;
    }
}
