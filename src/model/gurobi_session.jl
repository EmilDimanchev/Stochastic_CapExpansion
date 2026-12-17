using Gurobi

#==========

One Gurobi session (Gurobi.Env) per process, shared by every model that process builds.

Each open session takes one use of the Gurobi license, which on Della is shared by the whole university
(4,096 uses). A bare Gurobi.Optimizer opens a session per model, so a 16-zone job with 125 scenarios × 12
blocks held 1,501 uses, and three such jobs at once hit the limit ("Error 10009: use limit exceeded").
Sharing takes one use per process instead.

Attributes stay per model: Gurobi gives each model its own copy of the session's parameters, and
set_optimizer_attribute changes only that copy. A session can't be used by two threads at once, which
is fine here because each process solves its models one after the other.

==========#

const GUROBI_SESSION = Ref{Union{Nothing, Gurobi.Env}}(nothing)

# This process's session, opened on first use so that a run with another solver never needs a license
function gurobi_session()
    if GUROBI_SESSION[] === nothing
        GUROBI_SESSION[] = Gurobi.Env()
    end
    return GUROBI_SESSION[]
end

# Pass this to set_optimizer in place of Gurobi.Optimizer
gurobi_optimizer() = Gurobi.Optimizer(gurobi_session())
