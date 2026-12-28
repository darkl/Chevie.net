using System.Text;

namespace Chevie;

/// <summary>Square class of one fixed nonzero base-field multiplier at odd q.</summary>
public enum MultiplierSquareClass
{
    /// <summary>The two roots of X² = μ lie in the base field.</summary>
    Square,
    /// <summary>Frobenius exchanges the two roots of X² = μ.</summary>
    Nonsquare
}

/// <summary>A supplied formal base-field multiplier, or the constants ±1.</summary>
/// <remarks>No field generator or concrete root is selected. A formal name declares a nonzero
/// element of F_q; its square class is selected by <see cref="GSpClassCatalog"/>.</remarks>
public sealed class GSpMultiplier
{
    /// <summary>Identifier of the formal multiplier, or null for a constant.</summary>
    public string? Name { get; }
    /// <summary>Constant +1 or −1, or null for a formal multiplier.</summary>
    public int? Constant { get; }
    /// <summary>The constant multiplier one.</summary>
    public static GSpMultiplier One { get; } = new(1);
    /// <summary>The constant multiplier minus one; its square class depends on q modulo four.</summary>
    public static GSpMultiplier MinusOne { get; } = new(-1);

    /// <summary>Declares a nonzero base-field variable with a letter/underscore identifier.</summary>
    /// <exception cref="ArgumentException">The name is empty or contains characters other than letters, numbers and underscores, or starts with a number.</exception>
    public GSpMultiplier(string name)
    {
        ArgumentNullException.ThrowIfNull(name);
        var characters = name.EnumerateRunes().ToArray();
        if (characters.Length == 0 || !(Rune.IsLetter(characters[0]) || characters[0].Value == '_') ||
            characters.Any(c => !(Rune.IsLetterOrDigit(c) || Rune.IsNumber(c) || c.Value == '_')))
            throw new ArgumentException("Expected a symbolic identifier.", nameof(name));
        Name = name;
    }

    private GSpMultiplier(int constant) => Constant = constant;
}
