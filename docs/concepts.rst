Concepts
========

A simulation has two stages: a model, the reaction network, and a method that runs
it, either exact stochastic simulation or the mean-field ODE.

.. code-block:: text

    model builder (sir, ...)  -->  ReactionNetwork          -->  DirectMethodSimulator
    rates per head + initial       (state size, reactions        solve_mean_field
    counts                          with rate constants)

Specification
-------------

The state is a vector of counts, one entry per species. A
:class:`~cervoise.network.ReactionNetwork` holds the length of this vector and
:class:`~cervoise.network.Reaction` objects. As in the framework, a reaction
:math:`A` is given by two vectors over the state: its reactants :math:`N^A` and its
products :math:`M^A`. It changes the counts by :math:`r^A = M^A - N^A`. With the
state :math:`(S, I, R)`:

.. code-block:: python

    infection = Reaction(reactants=[1, 1, 0], products=[0, 2, 0], rate=0.3)
    recovery = Reaction(reactants=[0, 1, 0], products=[0, 0, 1], rate=0.1)
    network = ReactionNetwork(num_species=3, reactions=(infection, recovery))

Species have no names in the network: they are positions. The model that builds the
network says what each position means; :mod:`cervoise.models` defines
``S, I, R = 0, 1, 2``, so outputs read ``trajectory.counts[:, I]``. With space, the
state of node :math:`i` will sit at a fixed offset, so the thousands of positions of
a spatial model never need a name either.

The engine treats every reaction the same way, whatever it represents: an
infection, a recovery or, later, a move between two regions (one unit vector to
another). A reaction only involves a few species, so its vectors are stored as
:class:`~cervoise.sparse.SparseVector`: their non-zero entries only. Dense lists
like the ones above are converted.

The rate of a reaction is its **rate constant** :math:`k_A`, the rate of one group
of reactants. The simulators only read these vectors and rate constants: they know
nothing about populations, regions or what a reaction represents.

Rates
-----

Epidemiological rates are given **per head**, :math:`\beta_A`: for a first-order
reaction it is the usual rate (the inverse of a mean duration), for an infection
:math:`S + I \to 2I` it is the textbook transmission rate :math:`\beta`. The model
builder turns them into rate constants with the population size :math:`N`
(:func:`~cervoise.rates.rate_constant`),

.. math::

    k_A = \beta_A\, N^{\,1 - |N^A|},

where :math:`|N^A|` is the order of the reaction. A recovery keeps
:math:`k = \gamma`, an infection gets :math:`k_{SI} = \beta / N`. Simulating fewer
people with the same rates per head is therefore the down-sampling of the
framework: the fractions follow the same mean-field equations, with larger
fluctuations.

The builder reads :math:`N` from the initial counts it is given, for example
``sir(0.3, 0.1, initial_counts=[995, 5, 0])`` uses :math:`N = 1000`. The rate
constants and the starting state come from the same numbers, so they cannot
disagree. With space, each node gets its own size in the same way, from its own
initial counts.

Space
-----

:func:`~cervoise.spatial.spatial_network` puts one local network on each node of a
graph and links the nodes by hops. The state vector stacks the nodes: state
:math:`s` of node :math:`i` is at position :math:`i K + s`, so counts reshape to
``(nodes, K)``. Each node keeps the reactions and rate constants of its own local
network, for example ``[sir(beta, gamma, counts) for counts in node_counts]``, and
every state hops from :math:`i` to :math:`j` with the first-order reaction
:math:`X_{i,s} \to X_{j,s}` of rate :math:`d_{ij}` per person. Hops are ordinary
reactions: the simulators and the mean-field solver do not know about space.
Populations stay balanced on average when :math:`N_i d_{ij} = N_j d_{ji}`.

Execution
---------

The **propensity** of a reaction is the rate of one group times the number of groups,
with falling factorials:

.. math::

    a_A(\mathbf{x}) = k_A \prod_s x_s^{\underline{N^A_s}}.

:class:`~cervoise.simulation.DirectMethodSimulator` draws exact trajectories:
exponential waiting times of rate :math:`a_0 = \sum_A a_A`, and reaction :math:`A`
with probability :math:`a_A / a_0`. :func:`~cervoise.meanfield.solve_mean_field`
solves the large-population limit of the same network. The mean-field ODE is a
reference to validate the exact simulator (where counts are large), not a production
solver.

Recording and reproducibility
-----------------------------

Runs are recorded on a time grid chosen by the user: the counts at time :math:`t`
are the state after every event up to :math:`t`. The simulator stops at every
recording time and draws a fresh waiting time afterwards; the exponential law is
memoryless, so this does not change the law of the trajectories. The same mechanism
will stop runs where rates change (interventions) or where a run is paused. All runs of an
:class:`~cervoise.outputs.Ensemble` share the grid, so they are averaged point by
point. :func:`~cervoise.runs.run_ensemble` takes one seed per run, and run ``i`` uses
``numpy.random.default_rng(seeds[i])``: any run can be replayed alone with
:meth:`~cervoise.simulation.DirectMethodSimulator.run`, and an ensemble can be split
into several calls. The ensemble keeps the seeds of its runs.

What comes next
---------------

Erlang stages, reactions with a random outcome and the other modules of the
framework all produce larger reaction networks of the same form, as space does, so
the simulators above will not change. Agents change how an event is
applied, not which reaction fires. The refactor plan lists the phases.
