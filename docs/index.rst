CERVOISE
========

CERVOISE simulates epidemics as **reaction networks**: people are counted by health
state, and every event (an infection, a recovery) is a reaction that changes these
counts at random times. The simulation is exact (Gillespie's direct method), and the
same model also gives its mean-field ODE.

The mathematical framework is described step by step in
``share/mathematical_framework_step_by_step/main.pdf``. This first version covers
Step 1 of that document: one well-mixed population.

.. code-block:: python

    import numpy as np
    from cervoise import DirectMethodSimulator
    from cervoise.models import R, sir

    network = sir(transmission_rate=0.3, recovery_rate=0.1)
    initial = np.array([995, 5, 0])  # (S, I, R)
    times = np.linspace(0.0, 120.0, 121)

    simulator = DirectMethodSimulator(network, population_size=1000)
    trajectory = simulator.run(initial, times, np.random.default_rng(1))
    print(trajectory.counts[-1, R])

.. toctree::
   :maxdepth: 2

   installation
   concepts
   examples/index
   api
   development
