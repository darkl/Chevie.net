using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class TypeABranchTests
{
    private sealed record Request(string Kind, int Dimension, string? Form, int KernelOrder,
        string[]? KernelCoordinates, int[][]? Frobenius);
    private sealed record Choice(Request Request, string Id, int Index, int Step, int KernelOrder,
        int? Characteristic, int RequiredPrimePart, int ObstructionCount, int DeterminantIndex, int ScalarKernel,
        string[] Fields, bool[] Admitted);

    private static readonly Choice[][] Samples = Read<Choice>("determinant-branches.json")
        .GroupBy(c => (c.Request.Kind, c.Request.Dimension, c.Request.Form, c.Request.KernelOrder))
        .Select(g => g.ToArray()).ToArray();

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void ReplaysTheOrderedBranchMenuAndChecksNativeFieldAdmission(int index)
    {
        var expected = Samples[index];
        var request = expected[0].Request;
        var actual = request.Kind == "type-a"
            ? OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAForm>(request.Form!, true),
                request.Dimension, request.KernelOrder,
                request.KernelCoordinates?.Select(x => BigInteger.Parse(x)).ToArray(), request.Frobenius)
            : OrdinaryCharacterSelector.TypeABranches(Enum.Parse<TypeAGroup>(request.Kind, true), request.Dimension);
        Assert.Equal(expected.Select(b => b.Id), actual.Select(b => b.Id));
        for (var i = 0; i < actual.Count; i++)
        {
            var e = expected[i];
            var branch = actual[i];
            Assert.Equal(request.Dimension, branch.Dimension);
            Assert.Equal(2L * request.Dimension, branch.Modulus);
            Assert.Equal(e.Step, branch.Step);
            Assert.Equal(e.Index, branch.FieldIndex);
            Assert.Equal(e.Characteristic, branch.Characteristic);
            Assert.Equal(e.KernelOrder, branch.KernelOrder);
            Assert.Equal(e.RequiredPrimePart, branch.RequiredPrimePart);
            Assert.Equal(e.ObstructionCount, branch.ObstructionCount);
            Assert.Equal(e.DeterminantIndex, branch.DeterminantIndex);
            Assert.Equal(e.ScalarKernel, branch.ScalarKernel);
            Assert.Equal(e.Admitted, e.Fields.Select(q => branch.Admits(BigInteger.Parse(q))));
        }
    }

    [Fact]
    public void OmitsUnattainableIndicesAndSeparatesImagesFromAdjointGroups()
    {
        var su = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SU, 7);
        Assert.Equal([1L, 2L, 14L], su.Select(x => x.FieldIndex));
        Assert.Equal(14, su.Single(b => b.Admits(13)).FieldIndex);
        Assert.Throws<ArgumentOutOfRangeException>(() => su[0].Admits(6));
        var image = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PSU, 3).Single(b => b.Admits(2));
        var adjoint = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.PGU, 3).Single(b => b.Admits(2));
        Assert.NotEqual(image.Id, adjoint.Id);
        Assert.Equal((1, 3), (image.ObstructionCount, image.DeterminantIndex));
        Assert.Equal((3, 1), (adjoint.ObstructionCount, adjoint.DeterminantIndex));
    }

    [Fact]
    public void KeepsAnImmutableCentralPresentationAndRejectsInvalidActions()
    {
        BigInteger[] b = [1, 0];
        int[][] action = [[0, -1], [1, 0]];
        var branch = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 4, 4, b, action).Single();
        b[0] = 0;
        action[0][1] = 0;
        Assert.Equal(BigInteger.One, branch.KernelCoordinates[0]);
        Assert.Equal(-1, branch.Frobenius[0][1]);
        Assert.True(branch.Admits(4));
        Assert.False(branch.Admits(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SL, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 5, 2));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 2, 2, [1], [[1, 0]]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 2, 2, [1], [[1, 0], [0, 1]]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAForm.Linear, 2, 2, [1, 0], [[1, 1], [0, 1]]));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.TypeABranches(TypeAForm.Unitary, 15, 15, [1]));
    }
}
