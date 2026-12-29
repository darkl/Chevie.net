namespace Chevie;

/// <summary>One fixed space or one distinct reciprocal primary of a proper vector class.</summary>
public abstract class SpinVectorPrimary
{
    private protected SpinVectorPrimary() { }

    /// <summary>Jordan chain lengths in nonincreasing order.</summary>
    public abstract IReadOnlyList<int> Partition { get; }

    internal abstract LaurentPolynomial Order(SpinField field);
}

/// <summary>Fixed space with signed primitive forms in Cayley coordinates.</summary>
public sealed class SpinFixedPrimary : SpinVectorPrimary
{
    private readonly (int Length, int Count)[] chains;
    /// <inheritdoc/>
    public override IReadOnlyList<int> Partition { get; }
    /// <summary>The fixed eigenvalue +1 or −1.</summary>
    public int Eigenvalue { get; }
    /// <summary>One determinant sign for each distinct odd chain length, longest first.</summary>
    public IReadOnlyList<int> Signs { get; }
    /// <summary>Product of the primitive determinant signs on this fixed space.</summary>
    public int DeterminantSign { get; }
    /// <summary>Total dimension of this eigenspace.</summary>
    public int Dimension { get; }
    internal bool RepeatedOddLength { get; }

    /// <summary>Copies a fixed partition and its ordered Cayley determinants.</summary>
    /// <param name="eigenvalue">+1 or −1. The −1 space must have even dimension.</param>
    /// <param name="partition">Nonincreasing positive lengths. Each even length occurs evenly often.</param>
    /// <param name="signs">For each distinct odd length r, the square class ±1 of the determinant
    /// of the primitive form B(v,L^(r−1)v)/2 in the Cayley model, in decreasing order of r.</param>
    public SpinFixedPrimary(int eigenvalue, int[] partition, int[] signs)
    {
        if (eigenvalue is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(eigenvalue));
        ArgumentNullException.ThrowIfNull(partition);
        ArgumentNullException.ThrowIfNull(signs);
        Partition = Array.AsReadOnly((int[])partition.Clone());
        if (Partition.Count == 0) throw new ArgumentException("Supply a nonempty partition.", nameof(partition));
        for (var i = 0; i < Partition.Count; i++)
            if (Partition[i] < 1 || (i > 0 && Partition[i] > Partition[i - 1]))
                throw new ArgumentException("Use nonincreasing positive chain lengths.", nameof(partition));
        // GroupBy preserves the primitive sign order, longest length first.
        chains = Partition.GroupBy(n => n).Select(g => (g.Key, g.Count())).ToArray();
        Eigenvalue = eigenvalue;
        Dimension = Partition.Sum();
        if (eigenvalue == -1 && Dimension % 2 != 0)
            throw new ArgumentException("The −1 eigenspace must have even dimension.", nameof(partition));
        var required = 0;
        foreach (var (length, count) in chains)
        {
            if (length % 2 == 1)
            {
                required++;
                if (count > 1) RepeatedOddLength = true;
            }
            else if (count % 2 != 0)
                throw new ArgumentException("Each even chain length needs even multiplicity.", nameof(partition));
        }
        if (signs.Length != required)
            throw new ArgumentException("Supply one Cayley determinant per distinct odd length.", nameof(signs));
        Signs = Array.AsReadOnly((int[])signs.Clone());
        DeterminantSign = 1;
        foreach (var sign in Signs)
        {
            if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(signs));
            DeterminantSign *= sign;
        }
    }

    // SpinClassFusion.ts, fixedOrder (MIT, PROVENANCE.md). A primitive
    // multiplicity space is orthogonal at odd lengths and symplectic at
    // even lengths. The unipotent radical supplies the remaining dimension.
    internal override LaurentPolynomial Order(SpinField field)
    {
        var order = LaurentPolynomial.One;
        var index = 0;
        foreach (var (length, count) in chains)
        {
            var rank = count / 2;
            int? form = null;
            if (length % 2 != 0)
            {
                var sign = Signs[index++];
                if (count % 2 == 0) form = sign * field.MinusPower(rank);
                order *= 2;
            }
            order *= OrthogonalBlockChoice.FactorOrder(rank, form);
        }
        var dimension = Partition.Select((n, i) => n / 2 + (long)i * n).Sum();
        return order * LaurentPolynomial.Variable.Pow(checked((int)(dimension - order.Degree)));
    }
}

/// <summary>A free reciprocal pair with the quadratic mark of the chosen return torus.</summary>
public sealed class SpinFreePrimary : SpinVectorPrimary
{
    /// <inheritdoc/>
    public override IReadOnlyList<int> Partition => Block.Partition;
    /// <summary>Trace degree, return sign and Jordan partition on this reciprocal pair.</summary>
    public SpPrimary Block { get; }
    /// <summary>Quadratic character of the eigenvalue on the torus of order qᵈ − s.</summary>
    public int QuadraticSign { get; }
    internal int OppositeSign(SpinField field) =>
        QuadraticSign * SpinField.NegationSign(Block.Degree, Block.Sign, field.MinusOneSign);
    internal int SpinorContribution => Block.Multiplicity % 2 == 0 ? 1 : QuadraticSign;

    /// <summary>Declares a full reciprocal orbit away from ±1, conditional on its existence.</summary>
    /// <param name="degree">Positive trace degree d.</param>
    /// <param name="sign">+1 for a linear return, −1 for a unitary return.</param>
    /// <param name="quadraticSign">+1 for a square in the return torus, −1 for a nonsquare.</param>
    /// <param name="partition">Nonincreasing chain lengths at one root.</param>
    public SpinFreePrimary(int degree, int sign, int quadraticSign, params int[] partition)
    {
        if (quadraticSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(quadraticSign));
        Block = new SpPrimary(degree, sign, partition);
        if (!Block.Partition.SequenceEqual(partition))
            throw new ArgumentException("Use nonincreasing positive chain lengths.", nameof(partition));
        QuadraticSign = quadraticSign;
    }

    internal override LaurentPolynomial Order(SpinField field) =>
        TypeAJordanData.PrimaryCentralizer(Partition, Block.Degree, Block.Sign == -1);
}
