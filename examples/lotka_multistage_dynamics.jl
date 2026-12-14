# At t = 12 the first two populations carry over and a third enters at 0.5.
# Integrating the running cost separately on each interval is equivalent to
# carrying an accumulated cost state through the transition.
function lotka_multistage_rhs(state, control)
    prey, predator = state
    fishing = control[1]
    dx = prey * (1 - predator - 0.4fishing)
    dy = predator * (-1 + prey - 0.2fishing)
    length(state) == 2 && return [dx, dy]
    third = state[3]
    return [dx, dy, third * (predator - third - 0.3fishing)]
end

lotka_multistage_cost(state) = sum(x -> abs2(x - 1), state)
lotka_multistage_transition(state) = [state[1], state[2], oftype(state[1], 0.5)]
