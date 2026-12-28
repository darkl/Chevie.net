using System.Numerics;
using System.Text.Json;

namespace Chevie;

/// <summary>A supplied odd-dimensional similitude class in the scalar-times-SO chart g=c h.</summary>
/// <remarks>The SO eigenvalue marks describe h. The independent base-field variable c is
/// the actual scalar, not the multiplier c². All rational fixed labels remain on h.</remarks>
public sealed class GOOddJordanClass
{
    /// <summary>Normalized special-orthogonal Jordan profile h.</summary>
    public SOOddJordanClass OrthogonalClass { get; }
    /// <summary>Odd vector dimension 2n+1.</summary>
    public int Dimension => OrthogonalClass.Dimension;
    /// <summary>Canonical structural key for the normalized profile and fixed scalar chart.</summary>
    public string TypeName { get; }
    /// <summary>SO primary names followed by the base-field scalar c.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Scalar variable name in this chart.</summary>
    public string ScalarName => "c";
    /// <summary>Required and available distinct SO trace orbits.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => OrthogonalClass.OrbitCapacities;
    /// <summary>Exact number of classes, including all q−1 independent scalar values.</summary>
    public LaurentPolynomial ClassMultiplicity => (LaurentPolynomial.Variable - 1) * OrthogonalClass.ClassMultiplicity;
    /// <summary>Full GO/GSO centralizer (q−1) times the SO centralizer.</summary>
    public LaurentPolynomial CentralizerOrder => (LaurentPolynomial.Variable - 1) * OrthogonalClass.CentralizerOrder;
    /// <summary>Size of one class, unchanged by the independent scalar.</summary>
    public LaurentPolynomial ClassSize => OrthogonalClass.ClassSize;
    /// <summary>Creates a class input from an immutable SO profile, without selecting a field.</summary>
    /// <param name="orthogonalClass">Complete odd-dimensional SO Jordan profile of h.</param>
    public GOOddJordanClass(SOOddJordanClass orthogonalClass)
    {
        ArgumentNullException.ThrowIfNull(orthogonalClass);
        OrthogonalClass = orthogonalClass;
        Inputs = Array.AsReadOnly(orthogonalClass.Primary.Select(p => (p.Orbit, p.Block.FieldDegree)).Append(("c", 1L)).ToArray());
        TypeName = JsonSerializer.Serialize(new
        {
            dimension = Dimension,
            primary = orthogonalClass.Primary.Select(p => new { degree = p.Block.Degree, sign = p.Block.Sign, partition = p.Block.Partition }),
            positive = new { rank = orthogonalClass.Positive.Rank, label = orthogonalClass.Positive.UnipotentLabel },
            negative = orthogonalClass.Negative is { } n ? new { rank = n.Rank, witt = n.WittSign, label = n.UnipotentLabel } : null
        });
    }
}
