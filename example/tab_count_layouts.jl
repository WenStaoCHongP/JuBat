const TAB_COUNT_WIDTH = 24e-3
const TAB_COUNT_LAYOUTS = [
    (name="count_1_start", design="count", arc_fractions=[0.0]),
    (name="count_1", design="count", arc_fractions=[0.5]),
    (name="count_1_end", design="count", arc_fractions=[1.0]),
    (name="count_2", design="count", arc_fractions=[0.0, 0.5]),
    (name="count_2_start_end", design="count", arc_fractions=[0.0, 1.0]),
    (name="count_2_mid_end", design="count", arc_fractions=[0.5, 1.0]),
    [(name="count_$n", design="count", arc_fractions=collect(range(0, 1; length=n)))
        for n in 3:6]...,
]

function tab_count_welds(fractions, theta, p, width)
    first_angle, last_angle = first(theta), last(theta)
    a, b = p.cell.Rin, p.cell.layer / (2π)
    arc(angle) = JuBat.spiral_arc_length(a, b, first_angle, angle)
    foil_length = arc(last_angle)
    angle_at_arc(s) = iszero(s) ? first_angle :
        JuBat.jellyroll_tab_tip(theta, first_angle, a, b, s, true, "positive", 1)
    windows = map(fractions) do f
        left = f == 0 ? 0.0 : f == 1 ? foil_length - width : f * foil_length - width / 2
        right = f == 1 ? foil_length : left + width
        (angle_at_arc(left), angle_at_arc(right))
    end
    all(i -> windows[i][2] < windows[i+1][1], 1:length(windows)-1) ||
        throw(ArgumentError("正极焊窗重叠或相接"))

    # 用中点规则所要求的一侧边缘作为锚点，保留按展开弧长定义的完整焊窗。
    anchors = [JuBat.tab_window_side(left, first_angle, last_angle) == 1 ? left : right
        for (left, right) in windows]
    actual_windows = JuBat.foil_tab_windows(theta, anchors, a, b, width, "positive")
    all(isapprox(a, b; rtol=0, atol=5e-13) for (actual, target) in zip(actual_windows, windows)
        for (a, b) in zip(actual, target)) || error("集流箔锚角未复现目标焊窗")
    return (; anchors, windows=actual_windows,
        window_fractions=[(arc(left)/foil_length, arc(right)/foil_length) for (left, right) in actual_windows])
end
