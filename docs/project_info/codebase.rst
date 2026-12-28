
.. _codebase_intro:

Codebase and architecture
=========================

Snakemake is organized as a combination of a main package, a set of plugin interface packages for various functionalities (e.g. execution backends, storage, reporting), and plugin packages implementing those interfaces.
The development of the Snakemake main package as well as the plugin interfaces is hosted by the Snakemake GitHub organization (https://github.com/snakemake) and maintained by the :ref:`Snakemake core team <maintainers>`.
Many plugins are hosted by and developed within the Snakemake GitHub organization as well.
However, both Snakemake's plugin detection and the `plugin catalog <https://snakemake.github.io/snakemake-plugin-catalog/>`__ are designed to work seamlessly with plugins developed outside of the Snakemake GitHub organization and such contributions are highly encouraged.
Visually, Snakemake's architecture can be summarized as follows (note that some plugin interfaces are still in development and not yet available to the public):

.. image:: img/architecture.svg
    :alt: Snakemake architecture

The main package
----------------

Snakemake's main package can be partitioned into three levels.

#. The user-facing level, consisting of an API and a command line interface that uses the API under the hood.
#. The language level, implementing the language parser and thereby defining the workflow definition syntax.
#. The core level, implementing Snakemake's interpretation of rules defined via the language, the inference of jobs and their dependencies, as well as the actual execution of workflows as a combined usage of the various plugin types.

The user-facing level
^^^^^^^^^^^^^^^^^^^^^

Most users will interact with the command line interface of Snakemake.
The command line interface of Snakemake is defined in `snakemake/cli.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/cli.py>`__ using Python's argparse module.
The module is responsible for parsing command-line arguments, setting up logging, and invoking the appropriate Snakemake API calls based on the provided arguments. It defines various argument groups for execution, grouping, reports, notebooks, utilities, output, behavior, remote execution, software deployment, conda, apptainer/singularity, environment modules, and internal use.

The main steps in `cli.py` include:

#. **Argument Parsing**: Using argparse to define and parse command-line arguments.
#. **Profile Handling**: Managing profiles for setting default command-line arguments.
#. **Logging Setup**: Configuring log handlers based on the provided arguments.
#. **API Invocation**: Converting parsed arguments into API calls to execute the workflow, generate reports, or perform other tasks.

The API (application programming interface) of Snakemake is defined in `snakemake/api.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/api.py>`__.
It provides a programmatic interface to Snakemake, allowing users to interact with Snakemake workflows through Python code.
It defines classes and methods for setting up and executing workflows, managing resources, and handling various settings.

The main components include:

#. ``SnakemakeApi``: The main entry point for interacting with Snakemake workflows programmatically. It provides methods for setting up workflows, deploying sources, and handling exceptions.
   Via the method ``SnakemakeApi.workflow()`` a workflow can be instantiated from a given snakefile, thereby returning a ``WorkflowApi`` object).
#. ``WorkflowApi``: A class for managing workflow-specific settings and operations, such as creating DAGs, linting workflows, and executing workflows.
   Via the method ``WorkflowApi.dag()`` a Directed Acyclic Graph (DAG) can be instantiated from the workflow, thereby returning a ``DAGApi`` object).
#. ``DAGApi``: A class for managing Directed Acyclic Graph (DAG) settings and executing workflows with specific executors and settings.

All parts of the API are designed to be used in combination with a set of `data classes <https://docs.python.org/3/library/dataclasses.html>`__ and `enumerations <https://docs.python.org/3/library/enum.html>`__ that define various settings in a type safe and readable way.
These classes are in part found under `snakemake/settings <https://github.com/snakemake/snakemake/blob/main/src/snakemake/settings>`__, and in part (where necessary) defined in the plugin interface packages.

The language level
^^^^^^^^^^^^^^^^^^

Snakemake offers a domain specific language (DSL) for defining workflows.
The syntax of the DSL is primarily defined via the implementation of the parser in `snakemake/parser.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/parser.py>`__.
A key feature of Snakemake's power is the fact that the language extends the syntax of Python with *directives* to define rules and other workflow specific controls.
Technically, this is implemented as a hierarchy of `Mealy machines <https://en.wikipedia.org/wiki/Mealy_machine>`__, each of which is responsible for one of the directives offered by the Snakemake DSL.
The parser first tokenizes a given snakefile using Python's builtin tokenizer, and then translates the tokens (that contain DSL tokens) into plain python tokens which translate the DSL specification into a plain Python specification of the workflow and all its items (e.g. the definition of rules).
The latter are then fed into the Python interpreter, thereby building up the workflow with all the defined rules.
During the token translation process, the Mealy machine hierarchy starts in a state accepting (and outputting) any Python token, and switches to appropriate sub-machines whenever a DSL-specifiy keyword is encountered.
The Mealy machines are implemented as Python classes, using abstract base classes to define common functionality.
The generated Python code invokes methods of the ``snakemake.workflow.Workflow`` (see :ref:`codebase_core`) class to build up the workflow.

.. _codebase_core:

The core level
^^^^^^^^^^^^^^

The core level of Snakemake is responsible for interpreting the rules defined via the language, inferring jobs and their dependencies, and executing workflows. The most important components of the core level include:

Workflow
""""""""
The ``Workflow`` class (`snakemake/workflow.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/workflow.py>`__) is the central class representing a Snakemake workflow. It manages the rules, config, resources, and execution settings. The `Workflow` class is responsible for parsing the workflow definition, creating the Directed Acyclic Graph (DAG) of jobs, and orchestrating the execution of the workflow. It interacts with other core components like `Rule`, `DAG`, and `Scheduler` to manage the workflow execution.

Rule
""""
The `Rule` class (`snakemake/rules.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/rules.py>`__) represents a single rule in the workflow. A `Rule` defines the input, output, and parameters for a specific step in the workflow. It also includes directives for resources, conda environments, and containerization. The `Rule` class interacts with the `Workflow` class to define the workflow structure and with the `DAG` class to manage job dependencies.

DAG
"""
The `DAG` class (`snakemake/dag.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/dag.py>`__) represents the Directed Acyclic Graph (DAG) of jobs in the workflow. It is responsible for inferring the order of job execution, detecting cycles, and managing job dependencies. The `DAG` class interacts with the `Workflow`, `Rule`, and `Scheduler` classes to manage the workflow execution.

Persistence
"""""""""""
The `Persistence` class (`snakemake/persistence/__init__.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/persistence/__init__.py>`__) manages the persistent storage of metadata and provenance information. The `Persistence` class interacts with the `Workflow` and `DAG` classes to manage workflow state.

Each output file gets a ``MetadataRecord`` (``snakemake/persistence/__init__.py``).
The file backend stores it as JSON, and the DB backend (``snakemake/persistence/db.py``) maps its fields to table columns.
Adding or changing a field of ``MetadataRecord`` or of one of the ORM classes in ``db.py`` therefore needs a step in ``DbPersistence._migrate_schema`` that upgrades existing databases.
``test_persistence_backend_db_schema_migration`` in ``tests/tests.py`` fails if a column is missing after upgrading a database written by Snakemake 9.x.

Scheduler
"""""""""
The `Scheduler` class (`snakemake/scheduling/job_scheduler.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/scheduling/job_scheduler.py>`__) is responsible for scheduling jobs for execution. It uses the DAG to determine the order of job execution, taking into account resource constraints and job priorities. The `Scheduler` class interacts with the `Workflow`, `DAG`, and `Rule` classes to manage job scheduling.

PathModifier
""""""""""""
The `PathModifier` class (`snakemake/path_modifier.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/path_modifier.py>`__) is a utility class for handling path modifications such as the handling of remote storage or module imports. It ensures that paths are correctly managed and modified according to the workflow's requirements. The `PathModifier` class interacts with the `Workflow` and `_IOFile` classes to manage file paths.

Sourcecache
"""""""""""
The `Sourcecache` class (`snakemake/sourcecache.py <https://github.com/snakemake/snakemake/blob/main/src/snakemake/sourcecache.py>`__) handles the caching of source files. It ensures that remote source files are efficiently managed and reused across workflow executions. The `Sourcecache` class interacts with the `Workflow` and `_IOFile` classes to manage source files.

Besides these central classes, the following modules add additional functionality:

logging
"""""""
The ``logging`` module (`snakemake/logging <https://github.com/snakemake/snakemake/blob/main/src/snakemake/logging.py>`__) manages Snakemake's logging infrastructure and adapts output based on execution context. The central ``LoggerManager`` class orchestrates logging behavior, ensuring appropriate output whether Snakemake runs in the main process, subprocesses, or remote execution environments. In the main process, it provides detailed progress information and colored console output. In subprocess mode (when ``log_errors_only`` is set), it minimizes output to only errors to prevent cluttering during parallel job execution. The module supports plugin-based handlers for custom logging backends and creates timestamped log files in ``.snakemake/log/`` when file logging is enabled.

ioutils
"""""""
The ``ioutils`` module (`snakemake/ioutils <https://github.com/snakemake/snakemake/blob/main/src/snakemake/ioutils>`__) implements semantic helper functions for handling input and output files as well as non-file parameters in the workflow.

linting
"""""""
The ``linting`` module (`snakemake/linting <https://github.com/snakemake/snakemake/blob/main/src/snakemake/linting>`__) implements static code analysis functionality for giving hints on discovered anti-patterns in a given workflow definition.

script
""""""
The ``script`` module (`snakemake/script <https://github.com/snakemake/snakemake/blob/main/src/snakemake/script>`__) implements Snakemake's integration with scripting languages like R or Julia.


Plugins
^^^^^^^

Various functionalities of Snakemake are organized via plugins (e.g. supporting different execution backends or remote storage).
For each type of plugin, Snakemake offers an interface package.
Interface packages provide a stable API for the communication between the main Snakemake and the plugin.
They are independently (and semantically) versioned and aim to avoid breaking changes, so that plugins will rarely have to be modified and should remain compatible with a wide range of Snakemake versions for a long time.

Interfaces
""""""""""

Interface packages offer a set of strongly typed abstract base classes that have to be implemented by the respective plugins, thereby rigorously defining what functionality a plugin has to offer and to which structures of the main Snakemake it has access.
Each interface package comes with a test suite, that tests any implementing plugin in terms of (ideally) all kinds of plugin usages.

Naming
""""""

Plugins have to follow a naming convention, controlling how they are findable via `pypi <https://pypi.io>`__.
The convention state that the plugin has to be named as ``snakemake-<type>-plugin-<name>`` with ``<type>`` being the type of plugin (e.g. ``storage``) and ``<name>`` being the name of the plugin (e.g. ``s3``).

Plugin catalog
""""""""""""""

Leveraging this standardized naming, Snakemake automatically collects all plugins from pypi and presents them in the `Snakemake plugin catalog <https://snakemake.github.io/snakemake-plugin-catalog>`__.
The catalog automatically generates usage documentation for each plugin, gives credit to authors, and provides links to the respective github repositories.
Plugin authors can extend the catalog documentation for their plugin by providing markdown files ``docs/intro.md`` and ``docs/further.md`` in the plugin repository in order to show an introductory paragraph as well as extensive non-standard documentation (like usage examples or other plugin specific information) in the catalog.
See the `Slurm executor plugin <https://github.com/snakemake/snakemake-executor-plugin-slurm/tree/main/docs>`__ for an example on how that may be specified.
You can see how its output is rendered in the catalog `here <https://snakemake.github.io/snakemake-plugin-catalog/plugins/executor/slurm.html>`__ .

Scaffolding
"""""""""""

Via `Snakedeploy <https://snakedeploy.readthedocs.io/en/stable/snakemake_developers/scaffold_snakemake_plugins.html>`__ (and `Pixi <https://pixi.prefix.dev/latest/>`__), plugins can be automatically scaffolded, leading to all files for plugin implementation, testing and package building being generated as skeletons.
The developer then only needs to implement extensively annotated abstract methods of base classes provided by the respective interface package.
After pushing the plugin code into a new GitHub repository, testing, release-automation, and pypi upload then work out of the box.
Have a look at the scaffold files in Snakedeploy (e.g. the init file for `storage plugins <https://github.com/snakemake/snakedeploy/blob/main/snakedeploy/templates/plugins/storage-plugins/init.py>`__) on how that may look.

Once all methods of all scaffolded classes are implemented, the plugin is ready to be tested.

Continuous testing is conducted via Github Actions, defined in the file ``.github/workflows/ci.yml``.
In case the testing needs additional software or services to be deployed for the plugin to be tested, this can happen inside that file, prior to the step that invokes pytest.
