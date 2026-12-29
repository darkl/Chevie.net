using System.Collections;
using System.Numerics;

namespace Chevie.Tests;

public class IsometrySnapshotTests
{
    [Fact]
    public void DirectAndReplayedIsometryValuesUseTheSameValidatedStarts()
    {
        var full = OrdinaryCharacterSelector.OEven(2);
        var row = full.Characters(limit: 1).Items.Single();
        var column = full.Classes(limit: 1).Items.Single();
        var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(2, 8) };
        var expected = full.Specialize(full.Representative(row.Id, column.Id, 9, roots, [1, 2]));
        var direct = full.Expression(row.Id, column.Id).Native.Specialize(9, roots, new ChangingStarts());
        Assert.Equal(expected.Terms, direct.Terms);
        Assert.Equal(expected.Value, direct.Value);
    }

    [Fact]
    public void ProperFramesAlsoUseTheValidatedStartsForEveryPhase()
    {
        var proper = OrdinaryCharacterSelector.SOEven(2);
        var row = proper.Characters(limit: 1).Items.Single();
        var column = proper.Classes(limit: 1).Items.Single();
        var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(2, 8) };
        var expected = proper.Specialize(proper.Representative(row.Id, column.Id, 9, roots, [1, 2]));
        var direct = proper.Specialize(row.Id, column.Id, 9, roots, new ChangingStarts());
        Assert.Equal(expected.Terms, direct.Terms);
        Assert.Equal(expected.Value, direct.Value);
    }

    // A read-only view need not be immutable. Subsequent reads of a start
    // would substitute a zero exponent after the signed orbit checks.
    private sealed class ChangingStarts : IReadOnlyList<BigInteger>
    {
        private readonly BigInteger[] starts = [1, 2];
        public int Count => starts.Length;
        public BigInteger this[int index]
        {
            get
            {
                var value = starts[index];
                starts[index] = 0;
                return value;
            }
        }

        public IEnumerator<BigInteger> GetEnumerator()
        {
            for (var i = 0; i < Count; ++i) yield return this[i];
        }
        IEnumerator IEnumerable.GetEnumerator() => GetEnumerator();
    }
}
