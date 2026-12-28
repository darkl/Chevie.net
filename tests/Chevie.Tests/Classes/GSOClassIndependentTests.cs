using System.Numerics;

namespace Chevie.Tests;

public class GSOClassIndependentTests
{
    [Theory]
    [InlineData(3, 1, 3)]
    [InlineData(3, 2, 3)]
    [InlineData(5, 1, 1)]
    [InlineData(5, 2, 1)]
    [InlineData(5, 4, 1)]
    public void SplitFourSpaceAgreesWithIndependentTwoByTwoMatrixQuotient(int q, int multiplier, int residue)
    {
        // X -> A X B^-1 preserves det(X) up to det(A)/det(B).
        // Its kernel consists of the common scalars. Enumerate GL2 only.
        var matrices = (from a in Enumerable.Range(0, q)
                        from b in Enumerable.Range(0, q)
                        from c in Enumerable.Range(0, q)
                        from d in Enumerable.Range(0, q)
                        let g = new Matrix(a, b, c, d)
                        where g.Det(q) != 0
                        select g).ToArray();
        var classes = new List<Matrix>();
        var column = new Dictionary<Matrix, int>();
        var centralizers = new List<int>();
        foreach (var g in matrices)
        {
            if (column.ContainsKey(g)) continue;
            var orbit = matrices.Select(x => x.Multiply(g, q).Multiply(x.Inverse(q), q)).ToHashSet();
            foreach (var h in orbit) column.Add(h, classes.Count);
            classes.Add(g); centralizers.Add(matrices.Length / orbit.Count);
        }
        var seen = new HashSet<(int, int)>();
        var expected = new Dictionary<BigInteger, BigInteger>();
        for (var i = 0; i < classes.Count; i++)
            for (var j = 0; j < classes.Count; j++)
            {
                if (Mod(classes[i].Det(q) - multiplier * classes[j].Det(q), q) != 0 || seen.Contains((i, j))) continue;
                var orbit = Enumerable.Range(1, q - 1).Select(z => (column[classes[i].Scale(z, q)], column[classes[j].Scale(z, q)])).ToHashSet();
                seen.UnionWith(orbit);
                var stabilizer = (q - 1) / orbit.Count;
                var centralizer = centralizers[i] * centralizers[j] * stabilizer / (q - 1);
                expected[centralizer] = expected.GetValueOrDefault(centralizer) + 1;
            }
        var square = Enumerable.Range(1, q - 1).Any(x => x * x % q == multiplier);
        var catalog = new GSOClassCatalog(4, 1, square ? MultiplierSquareClass.Square : MultiplierSquareClass.Nonsquare, residue);
        var actual = new Dictionary<BigInteger, BigInteger>();
        foreach (var (family, count) in catalog.Specialize(q))
        {
            var centralizer = family.Class.CentralizerOrder.Evaluate(q);
            Assert.True(centralizer.IsInteger);
            actual[centralizer.Numerator] = actual.GetValueOrDefault(centralizer.Numerator) + count;
        }
        Assert.Equal(expected.OrderBy(p => p.Key), actual.OrderBy(p => p.Key));
        Assert.Equal((q - 1) * q * q * (q * q - 1) * (q * q - 1), catalog.GroupOrder.Evaluate(q).Numerator);
    }

    [Fact]
    public void VeryEvenTensorAxesRemainDistinctAndDiagonalRationalMarksActTogether()
    {
        var square = new GSOClassCatalog(4, 1, MultiplierSquareClass.Square, 3);
        var axes = square.ClassTypes.Where(f => f.Class.Primary.Count == 0 && f.Class.Positive?.Labels.Count == 2).ToArray();
        Assert.Equal(2, axes.Length);
        Assert.Equal(new[] { "11,2", "2,11" }, axes.Select(f => f.Class.Positive!.UnipotentLabel));
        Assert.NotEqual(axes[0].Id, axes[1].Id);
        Assert.All(axes, f => Assert.Equal(new BigInteger(8), f.Class.ClassSize.Evaluate(3).Numerator));
        Assert.All(axes, f => Assert.Equal(new BigInteger(2), f.Class.Multiplicity(3)));
        var eight = new GSOClassCatalog(8, 1, MultiplierSquareClass.Square, 1);
        var a = new SOEvenBlock(2, 1, "2,2(11)"); var b = new SOEvenBlock(2, 1, "2,2(2)");
        GSOJordanClass Pair(SOEvenBlock p, SOEvenBlock m) => eight.ClassInfo(new SOEvenJordanClass(8, 1, [], p, m), 2);
        var equal = Pair(a, a); var unequal = Pair(a, b);
        Assert.Equal(equal.TypeName, Pair(b, b).TypeName);
        Assert.Equal(unequal.TypeName, Pair(b, a).TypeName);
        Assert.NotEqual(equal.TypeName, unequal.TypeName);
        Assert.Equal(2, equal.RationalMarks.Count);
        Assert.Equal(2, unequal.RationalMarks.Count);
    }

    [Theory]
    [InlineData(1, 2)]
    [InlineData(-1, 1)]
    public void QuadraticReturnAtNineKeepsItsWittFormAndProperScalarOrder(int witt, int scalarOrder)
    {
        var catalog = new GSOClassCatalog(4, witt, MultiplierSquareClass.Nonsquare, 1);
        var c = catalog.ClassInfo([], new SOEvenBlock(1, witt, "11"), 2);
        Assert.Equal(2, c.FullScalarOrder);
        Assert.Equal(scalarOrder, c.ScalarOrder);
        Assert.Equal(witt, c.Exchanged!.WittSign);
        Assert.Equal(new BigInteger(2 * 8 * (81 - witt)), c.CentralizerOrder.Evaluate(9).Numerator);
        Assert.Equal(BigInteger.One, c.Multiplicity(9));
        c.ValidateRepresentative(9, new Dictionary<string, Rational> { { "mu", new(1, 8) }, { "c", new(1, 16) } });
        var opposite = catalog.ClassInfo([], new SOEvenBlock(1, witt, "11"), 2, SOOrientation.Odd);
        Assert.NotEqual(c.TypeName, opposite.TypeName);
        Assert.Equal(c.CentralizerOrder, opposite.CentralizerOrder);
    }

    [Fact]
    public void NonprimeUnitaryTraceUsesTheMultiplierNormAndFullDecoratedOrder()
    {
        var catalog = new GSOClassCatalog(4, 1, MultiplierSquareClass.Nonsquare, 1);
        var c = catalog.ClassInfo([new SpPrimary(1, -1, [1, 1])], fullScalarOrder: 2);
        var values = new Dictionary<string, Rational> { { "mu", new(1, 8) }, { "c", new(1, 16) }, { "x1", new(5, 16) } };
        c.ValidateRepresentative(9, values);
        Assert.Equal(new BigInteger(72), c.ClassSize.Evaluate(9).Numerator);
        values["x1"] = new(1, 80);
        Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(9, values));
        var nonfixed = catalog.ClassInfo([new SpPrimary(1, -1, [1, 1])]);
        nonfixed.ValidateRepresentative(9, values);
        Assert.Throws<ArgumentException>(() => nonfixed.ValidateRepresentative(9,
            new Dictionary<string, Rational>(values) { { "extra", Rational.Zero } }));
    }

    [Theory]
    [InlineData(1)]
    [InlineData(-1)]
    public void FourDimensionalClassCountsMatchTheTensorAndHermitianInventoriesAtNine(int witt)
    {
        // For the Hermitian model GL2(q²)/U1, the split-primary inventory gives
        // (q²−1)/2 classes on either multiplier branch. The elliptic inventory
        // gives (q²−1)/2 on squares and (q²+3)/2 on nonsquares. Scalar and
        // scalar-Jordan classes contribute four only on the square branch.
        var q = 9;
        var square = witt == 1 ? q * q + 2 * q + 3 : 4 + (q * q - 1) / 2 + (q * q - 1) / 2;
        var nonsquare = witt == 1 ? q * q + 2 * q + 1 : (q * q - 1) / 2 + (q * q + 3) / 2;
        Assert.Equal(new BigInteger(square), new GSOClassCatalog(4, witt, MultiplierSquareClass.Square, 1).ClassCount(q));
        Assert.Equal(new BigInteger(nonsquare), new GSOClassCatalog(4, witt, MultiplierSquareClass.Nonsquare, 1).ClassCount(q));
    }

    [Fact]
    public void ImpossibleRootStrataAndScopeStayExplicitAtArbitraryPrecision()
    {
        var catalog = new GSOClassCatalog(4);
        var identity = new SOEvenJordanClass(4, 1, [], new SOEvenBlock(2, 1, "11,11"));
        var impossible = catalog.ClassInfo(identity, 2);
        Assert.False(impossible.ClassExists(9));
        Assert.Equal(LaurentPolynomial.Zero, impossible.ClassMultiplicity);
        var q = BigInteger.Pow(3, 100);
        catalog.ClassInfo(identity).ValidateRepresentative(q, new Dictionary<string, Rational> { { "mu", Rational.Zero }, { "c", Rational.Zero } });
        Assert.Throws<ArgumentException>(() => impossible.ValidateRepresentative(9,
            new Dictionary<string, Rational> { { "mu", Rational.Zero }, { "c", Rational.Zero } }));
        var semi = new GSOClassCatalog(4, semisimpleOnly: true);
        var regular = new SOEvenJordanClass(4, 1, [], new SOEvenBlock(2, 1, "2,2(11)"));
        Assert.Throws<ArgumentException>(() => semi.ClassInfo(regular));
        var nonsemisimple = catalog.ClassTypes.First(f => !f.Class.IsSemisimple);
        Assert.Throws<ArgumentException>(() => semi.Class(nonsemisimple.Id));
    }

    [Fact]
    public void GuardsFrameScopeResidueAndNativeReplayWithoutBoundingFieldSize()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOClassCatalog(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOClassCatalog(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOClassCatalog(4, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GSOClassCatalog(4, qMod4: 2));
        var square = new GSOClassCatalog(4, 1, MultiplierSquareClass.Square, 1);
        var nonsquare = new GSOClassCatalog(4, 1, MultiplierSquareClass.Nonsquare, 1);
        var first = square.Classes(limit: 1).Items[0];
        Assert.Throws<ArgumentException>(() => nonsquare.Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GSOClassCatalog(4, -1, MultiplierSquareClass.Square, 1).Class(first.Id));
        Assert.Throws<ArgumentException>(() => new GSOClassCatalog(4, 1, MultiplierSquareClass.Square, 3).Class(first.Id));
        Assert.Throws<ArgumentException>(() => square.Class(first.Id + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(15));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(8));
        Assert.Throws<ArgumentOutOfRangeException>(() => square.ClassCount(3));
        Assert.True(square.ClassCount(BigInteger.Pow(3, 100)) > long.MaxValue);
        Assert.Throws<ArgumentException>(() => square.ClassInfo([new SpPrimary(1, 1, [2])]));
        Assert.Throws<ArgumentException>(() => nonsquare.ClassInfo([new SpPrimary(1, -1, [1])]));
        Assert.Throws<ArgumentException>(() => nonsquare.ClassInfo([], new SOEvenBlock(1, -1, "11")));
        Assert.Throws<ArgumentOutOfRangeException>(() => nonsquare.ClassInfo([], new SOEvenBlock(1, 1, "11"), 3));
    }

    private readonly record struct Matrix(int A, int B, int C, int D)
    {
        internal int Det(int q) => Mod(A * D - B * C, q);
        internal Matrix Scale(int n, int q) => new(Mod(n * A, q), Mod(n * B, q), Mod(n * C, q), Mod(n * D, q));
        internal Matrix Multiply(Matrix r, int q) => new(Mod(A * r.A + B * r.C, q), Mod(A * r.B + B * r.D, q),
            Mod(C * r.A + D * r.C, q), Mod(C * r.B + D * r.D, q));
        internal Matrix Inverse(int q)
        {
            var determinant = Det(q);
            return new Matrix(D, -B, -C, A).Scale(Enumerable.Range(1, q - 1).Single(x => x * determinant % q == 1), q);
        }
    }
    private static int Mod(int x, int q) => (x % q + q) % q;
}
