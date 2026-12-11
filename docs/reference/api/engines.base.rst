linkelf.engines.base
====================

.. automodule:: linkelf.engines.base
   :no-members:

.. currentmodule:: linkelf.engines.base

.. autosummary::
   :toctree: generated

   EngineOptions
   SearchRecord
   Provenance
   Result
   Engine
   Solver
   Solvers
   SolverRegistry
   check_solver_inputs
   Observation
   Objective
   Optimizer
   NoSearch
   GridSearch
   BayesianSearch
   RunEvaluator
   RunScope
   RunOutcome

Constants
---------

.. autodata:: Mode

.. autodata:: SOLVER_INPUTS

.. autodata:: SOLVERS
   :no-value:

Methods
-------

.. autosummary::
   :toctree: generated

   BayesianSearch.positions
   Engine.evaluator
   Engine.objective
   Engine.run
   Objective.better
   Objective.bound
   Objective.value
   Optimizer.for_scenario
   Optimizer.options
   Optimizer.resolved
   Optimizer.search
   RunEvaluator.at
   RunEvaluator.chosen
   RunEvaluator.evaluate
   RunEvaluator.narrow
   RunEvaluator.points
   RunEvaluator.run
   RunEvaluator.scope
   RunScope.observe
   RunScope.scope
   Solver.__call__
   Solver.solve
   SolverRegistry.get
   SolverRegistry.make
   SolverRegistry.names
   SolverRegistry.register
   SolverRegistry.roles
   SolverRegistry.takes
