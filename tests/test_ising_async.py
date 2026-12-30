import jax.numpy as jnp

from grins.ising_bool import async_eval_next_state, sync_eval_next_state


def test_async_eval_next_state_uses_incoming_edges():
    """
    Asymmetric 3-node directed graph: A -> B, B -| C (indices 0, 1, 2).
    Convention in topo_adj: row = source, column = target.
    """
    topo_adj = jnp.array(
        [
            [0, 1, 0],   # A -> B
            [0, 0, -1],  # B -| C
            [0, 0, 0],   # C has no outgoing edges
        ],
        dtype=jnp.int16,
    )
    replacement_values = jnp.array([-1, 1], dtype=jnp.int16)

    cases = [
        # (prev_state, update_index, expected_next_state)
        (
            jnp.array([-1, 1, 1], dtype=jnp.int16),
            0,
            jnp.array([-1, 1, 1], dtype=jnp.int16),  # A has no inputs; stays -1
        ),
        (
            jnp.array([1, -1, 1], dtype=jnp.int16),
            1,
            jnp.array([1, 1, 1], dtype=jnp.int16),   # B gets +1 from A; flips to +1
        ),
        (
            jnp.array([1, 1, 1], dtype=jnp.int16),
            2,
            jnp.array([1, 1, -1], dtype=jnp.int16),  # C gets -1 from B; flips to -1
        ),
    ]

    for prev_state, update_index, expected in cases:
        actual = async_eval_next_state(
            prev_state, topo_adj, replacement_values, update_index
        )
        sync_next = sync_eval_next_state(prev_state, topo_adj, replacement_values)

        assert bool(jnp.array_equal(actual, expected)), (
            f"update_index={update_index}: got {actual.tolist()}, "
            f"expected {expected.tolist()}"
        )
        assert int(actual[update_index]) == int(sync_next[update_index])