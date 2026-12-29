using System.Numerics;

namespace Chevie.Tests;

public class SpinCharacterDegreeTests
{
    // Spin₃(q) = SL₂(q), Spin₄⁺(q) = SL₂(q) × SL₂(q), Spin₄⁻(q) = SL₂(q²).
    [Theory]
    [InlineData(1)]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(7)]
    public void RankOneAndTwoSymbolicClassCountsAndDegreeMasses(int residue)
    {
        var q = LaurentPolynomial.Variable;
        var order = q * (q.Pow(2) - 1);
        Check(3, 1, q + 4, order);
        Check(4, 1, (q + 4).Pow(2), order.Pow(2));
        Check(4, -1, q.Pow(2) + 4, order.Substitute(q.Pow(2)));

        void Check(int dimension, int witt, LaurentPolynomial count, LaurentPolynomial mass)
        {
            var catalog = new SpinCharacterCatalog(dimension, residue, witt);
            var number = LaurentPolynomial.Zero;
            var sum = LaurentPolynomial.Zero;
            foreach (var f in catalog.Families)
            {
                number += f.Multiplicity;
                sum += f.Multiplicity * f.Degree.Pow(2);
            }
            Assert.Equal(count, number);
            Assert.Equal(mass, sum);
        }
    }

    [Fact]
    public void DoubleCoversOfA5AndA6SeparateBothCentralSigns()
    {
        // Pullbacks from A₅ or A₆ have positive sign. The remaining rows are genuine.
        Check(new SpinCharacterCatalog(3, 5), 5, [1, 3, 3, 4, 5], [2, 2, 4, 6]);
        Check(new SpinCharacterCatalog(3, 1), 9, [1, 5, 5, 8, 8, 9, 10], [4, 4, 8, 8, 10, 10]);
        Check(new SpinCharacterCatalog(4, 3, -1), 3, [1, 5, 5, 8, 8, 9, 10], [4, 4, 8, 8, 10, 10]);

        static void Check(SpinCharacterCatalog catalog, int q, int[] positive, int[] negative)
        {
            var rows = catalog.Rows(q).ToArray();
            Assert.Equal(positive, rows.Where(r => r.CoveringSign == 1).Select(r => (int)r.Degree).Order());
            Assert.Equal(negative, rows.Where(r => r.CoveringSign == -1).Select(r => (int)r.Degree).Order());
            Assert.All(rows, r => Assert.Equal(r.CoveringSign == 1, r.ProjectiveOmega));
        }
    }

    [Fact]
    public void SplitFourSpaceRecoversBothFactorCenters()
    {
        // In SL₂(3) the three linear rows and the degree-three row kill −I.
        // The three degree-two rows have sign −1. V₀ and V₁ are the two factor centers.
        int[] signed = [1, 1, 1, 3, -2, -2, -2];
        var expected = from a in signed from b in signed
                       select (Math.Sign(a), Math.Sign(b), Math.Abs(a * b));
        var rows = new SpinCharacterCatalog(4, 3).Rows(3).ToArray();
        var actual = rows.Select(r => ((int)r.Volumes[0].RationalValue.Numerator,
            (int)r.Volumes[1].RationalValue.Numerator, (int)r.Degree));
        Assert.Equal(expected.Order(), actual.Order());
        Assert.All(rows, r => Assert.Equal((Cyclotomic)r.CoveringSign, r.Volumes[0] * r.Volumes[1]));
        foreach (var image in new[] { SpinImage.Omega, SpinImage.ProjectiveOmega })
        {
            var quotient = new SpinCharacterCatalog(4, 3, image: image);
            var count = image == SpinImage.Omega ? 25 : 16;
            Assert.Equal(count, quotient.Rows(3).Count());
            Assert.Equal(new BigInteger(count), quotient.Families.Aggregate(BigInteger.Zero, (a, f) => a + f.Count(3)));
            Assert.Equal(new Rational(count), quotient.Classes.ClassNumber.Evaluate(3));
        }
    }

    [Fact]
    public void TrialitySeparatesFourCentralSectorsAndThreeKernels()
    {
        // CTblLib 1.3.11, Spin₈⁺(3). The three nontrivial central sectors are permuted by triality.
        var rows = new SpinCharacterCatalog(8, 3).Rows(3).ToArray();
        var sectors = rows.GroupBy(r => (r.CoveringSign, r.Volumes[0])).ToArray();
        Assert.Equal(new[] { 80, 80, 80, 114 }, sectors.Select(g => g.Count()).Order());
        Assert.Equal(114, rows.Count(r => r.ProjectiveOmega));
        Assert.All(sectors, g => Assert.Equal(new BigInteger(4952179814400),
            g.Aggregate(BigInteger.Zero, (a, r) => a + r.Degree * r.Degree)));
        var omega = rows.Where(r => r.CoveringSign == 1).Select(r => r.Degree).Order().ToArray();
        foreach (var eta in new[] { 0, 1 })
        {
            var image = rows.Where(r => r.HalfSpin.Any(k => k.Quotient == eta));
            Assert.Equal(omega, image.Select(r => r.Degree).Order());
        }
    }

    [Fact]
    public void RankSevenExceptionalSteinbergSeparatesOddAndProperFrames()
    {
        var q = LaurentPolynomial.Variable;
        var degree = q.Pow(21);
        for (var i = 1; i < 7; i++) degree *= q.Pow(i) + (i % 2 == 0 ? 1 : -1);
        var odd = new SpinCharacterCatalog(15, 3, image: SpinImage.Omega).Spectra.First();
        var even = new SpinCharacterCatalog(14, 3, -1, SpinImage.Omega).Spectra.First();
        Assert.Equal(2, odd.RowCount);
        Assert.Equal(degree * (q.Pow(7) - 1) * new Rational(1, 2), odd.Degree);
        Assert.Equal(1, even.RowCount);
        Assert.Equal(degree, even.Degree);
    }
}
