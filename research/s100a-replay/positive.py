"""Test the routing checker on the published H set and on the same fold."""

from strips import WALK, S, verify_walk

from endcheck import H, Q, assignments, complete, marks, q_choices, word
from gather import canonical


def positive():
    assert S == word
    score, points = verify_walk(WALK)
    assert score == 48
    print("S100a", S)
    print("mrcoven94 walk", WALK, "contacts", score)
    h = {points[i - 1] for i in H}
    q = {points[i - 1] for i in Q}
    actual = {i: points[i - 1] for i in marks}
    for qs, mate, via in q_choices(h):
        if qs != q:
            continue
        for p in assignments(h, qs, mate, via):
            if p == actual:
                witness = complete(p)
                assert witness and verify_walk(witness)[0] == 48
                print(
                    "The unpruned routing checker retained the witness on H rows",
                    *canonical(h),
                )
                return
    raise AssertionError("Missing witness")


if __name__ == "__main__":
    positive()
