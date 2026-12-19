namespace Chevie;

/// <summary>A residual Sp row restricted to singleton Fourier families.</summary>
/// <remarks>Use <see cref="SpResidualCharacter"/> to allow nonuniform rows as well.</remarks>
public sealed class SpUniformResidual : SpResidualCharacter
{
    /// <summary>Selects a uniform row by its original catalog index.</summary>
    /// <param name="rank">Half the dimension of the residual symplectic factor.</param>
    /// <param name="characterIndex">Index in full table order. Rank one has Steinberg first, then the trivial character.</param>
    /// <exception cref="ArgumentOutOfRangeException">The rank is nonpositive or the row is outside the catalog.</exception>
    /// <exception cref="NotSupportedException">The row belongs to a nonsingleton Fourier family.</exception>
    public SpUniformResidual(int rank, int characterIndex) : base(rank, characterIndex)
    {
        if (!IsUniform)
            throw new NotSupportedException($"Residual row {RowName} requires a nonuniform correction.");
    }
}
