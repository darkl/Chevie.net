using System.Numerics;
using System.Text.Json;

namespace Chevie;

/// <summary>A rational Jordan family at one fixed multiplier in GSp(2n, q), for odd q.</summary>
/// <remarks>Construct with <see cref="GSpClassCatalog.ClassInfo"/> or enumerate its
/// <see cref="GSpClassCatalog.ClassTypes"/>. Equal primary decorations still require distinct
/// trace orbits. Rational fixed-space labels descend under one common similitude.</remarks>
public sealed class GSpJordanClass
{
    private readonly ReciprocalSupply supply;
    private readonly Lazy<LaurentPolynomial> centralizer;
    private readonly Lazy<LaurentPolynomial> size;
    /// <summary>The fixed-multiplier domain, including its chosen square-root orientation.</summary>
    public GSpClassCatalog Catalog { get; }
    /// <summary>The even vector dimension.</summary>
    public int Dimension => Catalog.Dimension;
    /// <summary>Free primary factors in native degree, sign, size and partition order.</summary>
    public IReadOnlyList<GSpTraceOrbit> Primary { get; }
    /// <summary>Canonical rational blocks, ordered plus before minus, or one exchanged block.</summary>
    public IReadOnlyList<GSpSelfDualBlock> SelfDual { get; }
    /// <summary>Canonical field-independent profile name in TsChevie order.</summary>
    public string TypeName { get; }
    /// <summary>All tuples in the single simultaneous similitude orbit, in canonical order.</summary>
    /// <remarks>Empty when there are no self-dual factors; otherwise has one or two tuples.
    /// The action is trivial on degree-two return factors.</remarks>
    public IReadOnlyList<IReadOnlyList<string>> SimilitudeOrbit { get; }
    /// <summary>Required and available distinct trace-orbit counts in every signed degree in use.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => supply.Capacities;
    /// <summary>Exact number of classes of this shape at one fixed multiplier, under the domain and capacity conditions.</summary>
    public LaurentPolynomial ClassMultiplicity => supply.Multiplicity.Value;
    /// <summary>Order of the rational centralizer in GSp, including its multiplier image.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Cardinality of one rational GSp conjugacy class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal GSpJordanClass(GSpClassCatalog catalog, SpPrimary[] primary, GSpSelfDualSelection selection)
    {
        Catalog = catalog;
        SelfDual = Array.AsReadOnly(selection.Blocks);
        SimilitudeOrbit = selection.Orbit;
        var index = 0;
        Primary = Array.AsReadOnly(primary.Select(p =>
        {
            string name;
            do { name = OrdinaryCharacterSelector.Name('x', index++); }
            while (name == catalog.Multiplier.Name || name == catalog.SquareRootName);
            return new GSpTraceOrbit(p, name, catalog.Multiplier);
        }).ToArray());
        TypeName = (catalog.MultiplierSquareClass == MultiplierSquareClass.Square ? "square|" : "nonsquare|") +
            JsonSerializer.Serialize(new {
                primary = primary.Select(p => new { degree = p.Degree, sign = p.Sign, partition = p.Partition }),
                selfDual = SelfDual.Select(b => new {
                    root = b.Root.ToString().ToLowerInvariant(), rank = b.Rank, unipotentLabel = b.UnipotentLabel
                })
            });
        supply = new(primary, catalog.OrbitCount);
        centralizer = new(() =>
        {
            var kernel = LaurentPolynomial.One;
            foreach (var p in primary)
                kernel *= TypeAJordanData.PrimaryCentralizer(p.Partition, p.Degree, unitaryReturn: p.Sign == -1);
            foreach (var b in SelfDual) kernel *= b.Centralizer;
            // The multiplier image has index equal to the joint rational-label orbit.
            return kernel * (LaurentPolynomial.Variable - 1) * new Rational(1, Math.Max(1, SimilitudeOrbit.Count));
        });
        size = new(() => ((LaurentPolynomial.Variable - 1) * SpJordanClass.GroupOrder(Dimension / 2)).DivideExact(CentralizerOrder));
    }

    /// <summary>Counts this family at a compatible odd prime power; zero denotes insufficient orbit supply.</summary>
    /// <exception cref="ArgumentException">The field or constant multiplier conflicts with the catalog domain.</exception>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        Catalog.ValidateField(fieldSize);
        return Count(fieldSize);
    }

    internal BigInteger Count(BigInteger fieldSize) => FamilyCount.Evaluate(fieldSize, ClassMultiplicity,
        OrbitCapacities.Select(c => (c.Required, c.Available)));
}
