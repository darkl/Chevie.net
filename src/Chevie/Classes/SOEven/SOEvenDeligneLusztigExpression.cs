using System.Numerics;

namespace Chevie;

/// <summary>A symbolic Deligne–Lusztig torus value on a marked class in even SO at odd q.</summary>
/// <remarks>The cycle and atom conventions are shared with Sp. Connected SO columns remain
/// separate until the total determinant of the transport is selected.</remarks>
public sealed class SOEvenDeligneLusztigExpression
{
    /// <summary>Supplied Jordan class, including connected labels and orientation.</summary>
    public SOEvenJordanClass Class { get; }
    /// <summary>Signed one-based images of defining-weight positions under wF.</summary>
    public IReadOnlyList<int> FrobeniusImages { get; }
    /// <summary>Defining-weight indices in cycle order, starting at each least index.</summary>
    public IReadOnlyList<IReadOnlyList<int>> TorusCycles { get; }
    /// <summary>Signed-cycle lengths in coordinate order.</summary>
    public IReadOnlyList<int> TorusDegrees { get; }
    /// <summary>Return signs in coordinate order.</summary>
    public IReadOnlyList<int> TorusSigns { get; }
    /// <summary>Orientation reversal from the Frobenius frame of each cycle.</summary>
    public IReadOnlyList<bool> TorusOddFrames { get; }
    /// <summary>Formal character names in coordinate order.</summary>
    public IReadOnlyList<string> Characters { get; }
    /// <summary>Character moduli q^L − sign in coordinate order.</summary>
    public IReadOnlyList<LaurentPolynomial> CharacterModuli { get; }
    /// <summary>Exact coefficients and ordered formal character atoms after determinant-one transport.</summary>
    public IReadOnlyList<SpDeligneLusztigTerm> Terms { get; }

    /// <summary>Allocates the signed torus to the class's rational centralizer blocks.</summary>
    /// <param name="label">A marked split or nonsplit vector class.</param>
    /// <param name="word">A type D word. Generator 0 swaps and negates weights 0,1. Generator i &gt; 0 swaps i−1,i.</param>
    /// <param name="characters">One distinct name per torus cycle.</param>
    /// <param name="maximumTerms">Positive bound on distinct marked points.</param>
    public SOEvenDeligneLusztigExpression(SOEvenJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(word);
        ArgumentNullException.ThrowIfNull(characters);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        var chart = TorusChart.EvenOrthogonal(label.Dimension / 2, label.WittSign, word, characters);
        (FrobeniusImages, TorusCycles, TorusDegrees, TorusSigns, TorusOddFrames, Characters, CharacterModuli) =
            (chart.Images, chart.Cycles, chart.Degrees, chart.Signs, chart.OddFrames, chart.Characters, chart.CharacterModuli());
        var linear = new SpTorusGreen();
        var orthogonal = new OrthogonalGreen();
        var blocks = new List<SpTorusPoints.Block>();
        foreach (var (name, p) in label.Primary)
            blocks.Add(new(p.Multiplicity, p.Degree, p.Sign, name, null, linear.Linear(p)));
        foreach (var (block, root) in new[] { (label.Positive, 1), (label.Negative, -1) })
            if (block != null)
                blocks.Add(new(block.Rank, 1, null, null, root, null, block.WittSign,
                    cycles => orthogonal.PrincipalTransports(block.Choice, cycles)));
        var cycles = chart.Degrees.Select((length, i) => new SpTorusPoints.Cycle(length, chart.Signs[i], Characters[i])).ToArray();
        var reverse = chart.OddFrames.Aggregate(label.Orientation == SOOrientation.Odd, (odd, frame) => odd ^ frame);
        Terms = SpTorusPoints.MatchBlocks(blocks, cycles, maximumTerms, LaurentPolynomial.One, reverse: reverse);
    }

    /// <summary>Evaluates the torus value at supplied class phases and torus-character exponents.</summary>
    /// <param name="fieldSize">Odd prime power of arbitrary size, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the class names x1, x2, … with rational turns modulo one.</param>
    /// <param name="exponents">One integer per torus cycle. Torus characters need not be regular.</param>
    /// <returns>The exact cyclotomic value and contributions in symbolic order.</returns>
    /// <exception cref="ArgumentException">A mark count, name, signed return or orbit-separation condition fails.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != Characters.Count)
            throw new ArgumentException("Supply one exponent per torus character.", nameof(exponents));
        var phases = SelectorPhases.Named(eigenvalues, Class.Primary.Count, i => Class.Primary[i].Orbit);
        SpCharacterDomain.ValidateOrbits(Class.Primary, [], fieldSize, phases, []);
        var pairing = new SpSpecialization(Class.Primary.Select(p => p.Orbit), fieldSize, phases, exponents);
        return pairing.SumTerms(Terms.Select(t => (t.Coefficient, pairing.TorusPhase(t))));
    }
}
