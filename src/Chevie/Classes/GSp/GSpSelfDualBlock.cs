namespace Chevie;

/// <summary>Root marking relative to the catalog's single chosen square root of μ.</summary>
public enum GSpRoot
{
    /// <summary>The chosen root ρ in F_q.</summary>
    Plus,
    /// <summary>The root −ρ in F_q.</summary>
    Minus,
    /// <summary>The pair {ρ, −ρ}, exchanged by Frobenius.</summary>
    Exchanged
}

/// <summary>A rational symplectic unipotent label on a rooted eigenspace of a GSp class.</summary>
/// <remarks>An exchanged factor is defined over F_(q²). Its label is retained over that return
/// field; a base-field nonsquare similitude acts trivially there.</remarks>
public sealed class GSpSelfDualBlock
{
    private readonly SpSelfDualBlock basis;
    internal SpSelfDualBlock Basis => basis;
    /// <summary>The oriented root or exchanged root pair.</summary>
    public GSpRoot Root { get; }
    /// <summary>Half the dimension of one eigenspace, before multiplying by the return degree.</summary>
    public int Rank => basis.Rank;
    /// <summary>One or two, according as Frobenius fixes or exchanges the roots.</summary>
    public int ReturnDegree => Root == GSpRoot.Exchanged ? 2 : 1;
    /// <summary>Exact rational Sp column in the return field, including its component suffix.</summary>
    public string UnipotentLabel => basis.UnipotentLabel;
    /// <summary>Jordan block sizes on one eigenspace.</summary>
    public IReadOnlyList<int> Partition => basis.Partition;
    /// <summary>Zero-based geometric class in the existing Sp provider.</summary>
    public int GeometricClassIndex => basis.GeometricClassIndex;
    /// <summary>Component class before the common similitude action.</summary>
    public int ComponentRepresentative => basis.ComponentRepresentative;
    /// <summary>The partner under a nonsquare base-field similitude.</summary>
    public string SimilitudePartner => ReturnDegree == 2 ? UnipotentLabel : basis.SimilitudePartner;

    /// <summary>Copies one exact rational label, with the rank measured on a single eigenspace.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The root is unknown or the rank is nonpositive.</exception>
    /// <exception cref="ArgumentException">The label is absent in the specified Sp rank.</exception>
    public GSpSelfDualBlock(GSpRoot root, int rank, string unipotentLabel)
        : this(root, Create(root, rank, unipotentLabel)) { }

    internal GSpSelfDualBlock(GSpRoot root, SpSelfDualBlock basis) => (Root, this.basis) = (root, basis);

    private static SpSelfDualBlock Create(GSpRoot root, int rank, string label)
    {
        if (!Enum.IsDefined(root)) throw new ArgumentOutOfRangeException(nameof(root));
        return new(1, rank, label);
    }

    internal GSpSelfDualBlock Partner => SimilitudePartner == UnipotentLabel ? this :
        new(Root, basis.SimilitudeConjugate());

    internal LaurentPolynomial Centralizer => ReturnDegree == 1 ? basis.Centralizer :
        basis.Centralizer.Substitute(LaurentPolynomial.Variable.Pow(2));
}
