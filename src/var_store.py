from pyomo.environ import Var, Binary, value

    # This is the shared store
BINARY_STORE = {}
VAR_STORE = {}


def collect_all_binaries(model):
    global BINARY_STORE
    store = {}

    for var in model.component_objects(Var, active=True):
        indices = list(var)
        if not indices:
            continue

        if var[indices[0]].domain is Binary:
            store[var.name] = {
                idx: (1.0 if value(var[idx]) >= 0.5 else 0.0)
                for idx in indices
            }

    BINARY_STORE = store
    return store


def read_binary_from_store(var_name):
    """
    Drop-in replacement for read_binary_from_pprint
    """
    return dict(BINARY_STORE.get(var_name, {}))

# -----------------------------
# Specific variable handling
# -----------------------------
def store_variable(model, var_name):
    """
    Store a specific Pyomo variable (scalar or indexed) in memory.
    """
    if not hasattr(model, var_name):
        raise KeyError(f"Variable '{var_name}' not found on model.")

    var = getattr(model, var_name)

    if var.is_indexed():
        VAR_STORE[var_name] = {
            idx: abs(float(value(var[idx])))
            for idx in var
        }
    else:
        VAR_STORE[var_name] = abs(float(value(var)))


def read_variable_from_store(var_name, default=None):
    """
    Read a stored variable from memory.
    """
    return VAR_STORE.get(var_name, default)