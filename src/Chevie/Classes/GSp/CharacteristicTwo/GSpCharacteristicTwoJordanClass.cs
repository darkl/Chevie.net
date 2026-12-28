using System.Collections.ObjectModel;
using System.Numerics;

namespace Chevie;

/// <summary>A characteristic-two GSp Jordan profile with original multiplier and eigenvalue marks.</summary>
/// <remarks>The original trace is x+mu/x. Its normalized roots are x/sqrt(mu), and all
/// fixed-space epsilon and rational-component labels are those of the isometry class.</remarks>
public sealed class GSpCharacteristicTwoJordanClass
{
    /// <summary>Fixed-multiplier catalog and naming chart.</summary>
    public GSpCharacteristicTwoClassCatalog Catalog { get; }
    /// <summary>Jordan profile of g/sqrt(mu), with canonical Sp variable names.</summary>
    public SpCharacteristicTwoJordanClass IsometryClass { get; }
    /// <summary>Defining vector dimension 2n.</summary>
    public int Dimension => IsometryClass.Dimension;
    /// <summary>Original free eigenvalues, reserving the multiplier name.</summary>
    public IReadOnlyList<GSpTraceOrbit> Primary { get; }
    /// <summary>Decoration at the unique root of x²=mu, or null.</summary>
    public SpCharacteristicTwoBlock? SelfDual => IsometryClass.SelfDual;
    /// <summary>Canonical decorated profile name, independent of the formal multiplier name.</summary>
    public string TypeName => IsometryClass.TypeName;
    /// <summary>Whether every primary and fixed-space block has size one.</summary>
    public bool IsSemisimple => IsometryClass.IsSemisimple;
    /// <summary>Exactly the original multiplier/eigenvalue names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Formal base-field multiplier, or the constant one.</summary>
    public CharacterArgument Multiplier { get; }
    /// <summary>The unique square-root operation in characteristic two; no additional mark is required.</summary>
    public CharacterArgument SquareRoot { get; }
    /// <summary>Required and available distinct trace orbits.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities =>
        IsometryClass.OrbitCapacities;
    /// <summary>Number of classes of this profile at one fixed multiplier.</summary>
    public LaurentPolynomial ClassMultiplicity => IsometryClass.ClassMultiplicity;
    /// <summary>Full GSp centralizer order (q−1) times its Sp counterpart.</summary>
    public LaurentPolynomial CentralizerOrder => (LaurentPolynomial.Variable - 1) * IsometryClass.CentralizerOrder;
    /// <summary>Cardinality of one class, equal to that of the normalized Sp class.</summary>
    public LaurentPolynomial ClassSize => IsometryClass.ClassSize;

    internal GSpCharacteristicTwoJordanClass(GSpCharacteristicTwoClassCatalog catalog, SpCharacteristicTwoJordanClass basis)
    {
        (Catalog, IsometryClass) = (catalog, basis);
        var multiplier = catalog.Multiplier;
        Multiplier = multiplier.Constant == 1 ? CharacterArguments.One : new CharacterArgument.Eigenvalue(multiplier.Name!, 1);
        SquareRoot = multiplier.Constant == 1 ? CharacterArguments.One : new CharacterArgument.EvenSquareRoot(Multiplier);
        var index = 0;
        Primary = Array.AsReadOnly(basis.Primary.Select(p =>
        {
            string name;
            do { name = OrdinaryCharacterSelector.Name('x', index++); } while (name == multiplier.Name);
            return new GSpTraceOrbit(p.Block, name, multiplier);
        }).ToArray());
        Inputs = Array.AsReadOnly((multiplier.Name is { } mu ? new[] { (mu, 1L) } : [])
            .Concat(Primary.Select(p => (p.Name, p.FieldDegree))).ToArray());
    }

    /// <summary>Counts this profile at one fixed multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger Multiplicity(BigInteger fieldSize) => IsometryClass.Multiplicity(fieldSize);

    /// <summary>Validates original marks and returns the corresponding Sp eigenvalue turns.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    /// <param name="eigenvalues">Exactly Inputs, including mu when formal, as rational turns.</param>
    /// <returns>An immutable dictionary in IsometryClass.Primary names, with x replaced by x/sqrt(mu).</returns>
    /// <remarks>The unique root has turn mu·q/2 modulo one, rather than the rational half-turn mu/2.</remarks>
    public IReadOnlyDictionary<string, Rational> NormalizeEigenvalues(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues) => Snapshot(fieldSize, eigenvalues).Normalized;

    internal (IReadOnlyDictionary<string, Rational> Original, IReadOnlyDictionary<string, Rational> Normalized) Snapshot(
        BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        SelectorFields.CharacteristicTwo(q);
        var (copy, phases) = SelectorPhases.Snapshot(values, Inputs.Count, i => Inputs[i].Name);
        var mu = Catalog.Multiplier.Name is null ? Rational.Zero : phases[0];
        if (!(mu * (q - 1)).IsInteger)
            throw new ArgumentException("The multiplier must belong to the base-field multiplicative group.", nameof(values));
        var root = TypeAClassPhases.ModuloOne(mu * (q / 2));
        var offset = Catalog.Multiplier.Name is null ? 0 : 1;
        var normalized = phases.Skip(offset).Select(p => TypeAClassPhases.ModuloOne(p - root)).ToArray();
        IsometryClass.ValidateOrbits(q, normalized);
        var result = new Dictionary<string, Rational>(StringComparer.Ordinal);
        for (var i = 0; i < normalized.Length; i++) result.Add(IsometryClass.Primary[i].Orbit, normalized[i]);
        return (copy, new ReadOnlyDictionary<string, Rational>(result));
    }
}
