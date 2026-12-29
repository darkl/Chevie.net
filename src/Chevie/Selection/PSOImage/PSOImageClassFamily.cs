using System.Numerics;

namespace Chevie;

/// <summary>A family of classes of SO±(2n,q)/{±I} in odd characteristic.</summary>
/// <remarks>Negation exchanges the fixed spaces and translates the free roots by half a turn.
/// Only SO conjugacy and scalar negation identify rational labels here.</remarks>
public sealed class PSOImageClassFamily
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Replayable class ID in the finite image, scoped to dimension, form and residue.</summary>
    public string Id { get; }
    /// <summary>SO label followed by the scalar order in the full isometry group.</summary>
    public string Label { get; }
    /// <summary>Canonical SO family, retaining its proper frame and connected labels.</summary>
    public SOEvenClassFamily Lift { get; }
    /// <summary>Proper orientation of the selected SO lift.</summary>
    public SOOrientation Orientation => Lift.Class.Orientation;
    /// <summary>Connected tuples of the selected lift in native order, with null for an absent space.</summary>
    public IReadOnlyList<(string? PlusOne, string? MinusOne)> Representatives => Lift.Representatives;
    /// <summary>Whether exchanging the fixed spaces preserves their full isometry labels.</summary>
    public bool SelfDualFixed { get; }
    /// <summary>Stabilizer order of the decorated spectrum under negation, before determinant transport.</summary>
    public int FullScalarOrder { get; }
    /// <summary>Order of the scalar stabilizer of the proper SO class, one or two.</summary>
    public int ScalarOrder { get; }
    /// <summary>Whether negation exchanges the two proper frames. The even frame then represents both.</summary>
    public bool FusedOrientations => ScalarOrder != FullScalarOrder;
    /// <summary>Signed reciprocal primaries in native order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>Free eigenvalue names and containing field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Orbit supply conditions before the scalar stabilizer test.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Lift.Capacities;
    /// <summary>Exact number of classes in this scalar stratum on the given residue branch.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Order of the SO centralizer multiplied by ScalarOrder/2.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of the SO class divided by its proper scalar stabilizer order.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    private PSOImageClassFamily(FamilyIdentity identity, int index, SOEvenClassFamily lift, bool fixedLabels,
        int fullOrder, int properOrder, LaurentPolynomial count)
    {
        (Lift, SelfDualFixed, FullScalarOrder, ScalarOrder, Multiplicity) = (lift, fixedLabels, fullOrder, properOrder, count);
        Label = lift.Label + " scalar " + fullOrder;
        Id = identity.Id("class", index, Label);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.FieldDegree)).ToArray());
        centralizer = new(() => lift.CentralizerOrder * new Rational(properOrder, 2));
        size = new(() => lift.ClassSize * new Rational(1, properOrder));
    }

    internal static IEnumerable<PSOImageClassFamily> Enumerate(FamilyIdentity identity,
        IEnumerable<SOEvenClassFamily> classes, int residue)
    {
        var index = 0;
        foreach (var lift in classes)
        {
            var (canonical, fixedLabels) = OrthogonalScalarAction.Profile(lift.Class);
            if (!canonical) continue;
            var primary = lift.Class.Primary.Select(p => p.Block);
            for (var order = 1; order <= 2; order++)
            {
                var count = TraceNegationCounts.Projective(primary, lift.Multiplicity, ReciprocalFamilySelector.OrbitCount,
                    MultiplierSquareClass.Square, fixedLabels, order, residue);
                if (count.IsZero) continue;
                var proper = OrthogonalScalarAction.ProperOrder(lift.Class.Orientation, order, primary);
                if (proper != order && lift.Class.Orientation == SOOrientation.Odd) continue;
                yield return new(identity, index++, lift, fixedLabels, order, proper, count);
            }
        }
    }

    internal BigInteger Count(BigInteger q) =>
        FamilyCount.Evaluate(q, Multiplicity, Capacities.Select(c => (c.Required, c.Available)));
}
