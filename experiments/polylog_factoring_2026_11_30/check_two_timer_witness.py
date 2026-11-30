"""Check a parameter witness against the two pinned Sulmone r44 arithmetic programs."""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from math import ceil, floor
from pathlib import Path
import runpy


def load_checked_file(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected source version: {path}")
    return runpy.run_path(str(path))


BASE = Q(".850583")
DEGREE = Q("1.00508")
TOP = Q(".737779")
SLACK = Q("1e-8")
CAP = Q("1.94313998")
FROZEN = Q("1.9431417")
TIMER = Q("1.943143")
SHARE = Q(".435313")
STOPS = (198232, 205098, 259156)
SCALAR = Q(".707107")
RATIO = Q(".71437")
BANDS = 2**18
CUTOFF = 2**20
GRID = 10**12
LEVELS = 42
FIRST_PARENT = Q(250000001933, 250000000000)


def ceiling_cuberoot(value):
    """Least 30-bit dyadic upper bound, verified without rounding."""
    scale = 2**30
    low, high = 0, scale
    assert 0 < value < 1
    while high - low > 1:
        mid = (high + low) // 2
        if Q(mid, scale)**3 < value:
            low = mid
        else:
            high = mid
    assert Q(low, scale)**3 < value < Q(high, scale)**3
    return Q(high, scale)


def independent_private_prices():
    step = TOP / BANDS
    rebate = 2 * SCALAR * step
    i, j, end = STOPS
    assert 0 < i < j < end < BANDS and 2 * SCALAR**2 > 1
    # Sum each occupied band's allocation directly. The source uses a closed sum.
    pending_rebates = []
    roots = []
    for share, indices in [(SHARE, range(1, i+1)), (1-SHARE, range(j+1, end+1))]:
        allocated = Q(9, 2) * rebate * step**2 * sum(index**2 for index in indices)
        residual = share - allocated
        tail = 2 * residual / (9 * TOP**2)
        assert 0 < residual < share and allocated + Q(9, 2)*TOP**2*tail == share
        pending_rebates.append(tail)
        roots.append(ceiling_cuberoot(residual))
    r1, r2 = pending_rebates
    u1, u2 = roots
    pending = rebate * (i+end-j) + r1+r2
    offset = BASE + SLACK
    z = 3*DEGREE*TOP**2/2
    assert z / BANDS**2 > Q(1, 2**40)
    assert 3 * min(rebate, r1, r2) / DEGREE > Q(1, 2**18)
    assert 3*pending/DEGREE - 1/z > 2
    assert min(u1, u2)*(TIMER-FROZEN) > Q("5e-7")
    for n in (41, 10**6 + 1, 2**800 + 37):
        for share, root, tail in zip((SHARE, 1-SHARE), roots, pending_rebates):
            length = floor(share*(n-1)) - 2
            mu = Q(9, 2)*TOP**2*tail
            assert 0 <= floor(mu*length/share) <= mu*(n-1) < root**3*(n-1)
        assert n-6 <= floor(SHARE*(n-1))+floor((1-SHARE)*(n-1))-4 <= n-5
    return {
        "shape draws": offset + pending,
        "first lower harvest": offset + pending + rebate,
        "first residual": offset + (end-j)*rebate + r1+r2 + TIMER*u1,
        "second lower harvest": offset + (end+1)*rebate + r2,
        "second residual": offset + r2 + TIMER*u2,
        "admissions": offset,
        "small-divisor split batch": Q("2.01")*TOP,
    }


def check(primary, review):
    prices = independent_private_prices()
    with redirect_stdout(StringIO()):
        # As a control, reproduce the published checker before changing the input.
        baseline_first = Q(100000160939, 10**11)
        assert review["verify_rectangular_witness"](FROZEN, 38, baseline_first, "source") > 0
        observed = primary["one_bank_witness"](
            BASE, DEGREE, TOP, SLACK, CAP, SCALAR, BANDS, Q(CUTOFF), RATIO, GRID,
            LEVELS, FIRST_PARENT, local_root_budget=True, largest_old_row="first lower harvest",
            label="modified", ordered_stops=STOPS, first_share=SHARE, residual_timer=(FROZEN, TIMER))
        old, height, z, width, near, _, _ = review["r18_old_costs"](
            BASE, DEGREE, TOP, SLACK, SCALAR, BANDS, CUTOFF, RATIO, local_roots=True)
        aux_degree, boxes = review["r18_cutoffs"](
            CAP, BASE, SLACK, CUTOFF, GRID, LEVELS, FIRST_PARENT)
        n = 2**800 + 37
        degree = review["r06_degree"](n, DEGREE)
        base_bits = ceil(BASE*degree*n.bit_length()/DEGREE)
        local = review["r18_local_boxes"](CAP, BASE, SLACK, aux_degree, boxes, base_bits, n, CUTOFF)
        depth = review["r13_rounding"](DEGREE, BASE, height, z, BANDS, CUTOFF, width, SLACK,
                                      near, Q(0), (), expected_depths=None, label="modified",
                                      top_ratio=RATIO, top_epsilon=Q(1,512))
    assert all(observed[key] == val for key, val in prices.items())
    old.pop("private screens")
    old.update(prices)
    runner_up = prices["first lower harvest"]
    assert max(old.values()) == runner_up < CAP
    assert len(local) == LEVELS + 1 and set(local.values()) == {CAP}
    assert sum(value == CAP for value in observed.values()) == LEVELS + 1
    assert max(value for value in observed.values() if value < CAP) == runner_up
    assert boxes[-2][2] == CUTOFF and all(box[2] < CUTOFF for box in boxes[:-2])
    joint = CAP - BASE - 2*SLACK
    assert min((2*w-debit)*BASE-joint-2*SLACK for w, _, _, debit in boxes) > SLACK
    moment = (depth+2+LEVELS+10)**3
    low, high = Q(n-1, degree)-1, Q(n, degree)
    first = floor(RATIO*height*high)
    second = base_bits + floor(Q(8,25)*(first-base_bits))
    assert 2*floor(height*low)-2*first-second > 20*moment**2*degree*n.bit_length()
    assert 2*ceil(height*high)+10*n.bit_length()+4 < 3*first
    assert ceil(z*low) > ceil(CUTOFF*base_bits)
    assert Q(255,512)*(1-height) - Q(513,512)*RATIO*height > Q("3e-6")
    assert height*(2-(2+Q(8,25))*RATIO) > Q(".13")
    # A necessary first-step condition at this particular base and rounding grid.
    def bottom_margin(c):
        budget = c-BASE-2*SLACK
        return Q(9,4)*BASE**2*budget**2-budget-BASE-3*SLACK-BASE/GRID
    assert bottom_margin(Q("1.9431399774281")) < 0 < bottom_margin(Q("1.9431399774282"))
    assert Q("1.9431365") < CAP < FROZEN
    print(f"Published control passed. {LEVELS} ideal levels and one rational entry attain {CAP}.")
    print(f"First parent {FIRST_PARENT}. Runner-up is the first lower harvest.")
    assert CAP - runner_up > Q("0.00000020")
    print("Runner-up margin exceeds 0.00000020.")
    print(f"Improvement over release 3.1.0: {FROZEN-CAP}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization to enable the checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("review", type=Path)
    args = parser.parse_args()
    primary = load_checked_file(args.ledger, "cdbf755351a5aa835e8138b80d66e81d5e7335f989b25aab45b3532a2e4474e1")
    review = load_checked_file(args.review, "1b1f93b4bbd7094355e6fee439bf013e96cbc017d465667070a8025f807adcff")
    check(primary, review)
