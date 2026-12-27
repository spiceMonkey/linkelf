"""The tools, resources and prompts on the Model Context Protocol, over stdio.

:func:`build_server` puts :data:`~linkelf.mcp_server.tools.TOOLS`, the resources of :mod:`linkelf.mcp_server.resources` and the prompts
of :mod:`linkelf.mcp_server.prompts` on the MCP Python SDK's low-level server (``mcp.server.lowlevel.Server``, its constructor-based handlers), which serves the protocol's
revision 2026-07-28 (stateless: no session) and the handshake of the revisions before it. The low-level server is used rather than
``MCPServer``, whose decorators derive each tool's schemas from Python type hints: here each tool's schemas are written out
(:mod:`~linkelf.mcp_server.tools`), so what a client sees does not move with the SDK's schema generator, and the tools need no SDK to
be read, tested or called (:func:`~linkelf.mcp_server.tools.call_tool`).

What the server does with a call: it checks the arguments against the tool's input schema (JSON Schema 2020-12) and refuses them,
naming the first mismatch, before the tool runs; it runs the tool in a worker thread, so a slow build does not hold the connection; it
answers with the tool's structured result and its text, or, for a refusal, a tool error (``isError``) carrying the message, which says
how to put it right. A failure the tool did not expect is a tool error too, with its type and message: the server runs on the user's
own machine. It installs no telemetry: the SDK's OpenTelemetry middleware, which makes a span of every message for an exporter when
one is installed, is taken off. It serves stdio only and reaches no network.

The SDK is the package's extra (``linkelf[mcp]``) and is imported when a server is built, so this module, like the rest
of :mod:`linkelf.mcp_server`, imports without it.
"""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from linkelf.mcp_server.store import Workspace

__all__ = ["SERVER_NAME", "SDK_MISSING", "build_server", "run_stdio"]

#: the name the server gives itself
SERVER_NAME = "linkelf"
#: what is said when the SDK is not installed: one line, how to install it
SDK_MISSING = 'linkelf-mcp needs the MCP SDK, the "mcp" extra of linkelf: pip install "linkelf[mcp] @ git+https://github.com/spiceMonkey/linkelf#subdirectory=packages/linkelf"'


def _sdk():
    try:
        import anyio
        import mcp_types
        from mcp.server.lowlevel import Server
        from mcp.shared.exceptions import MCPError
    except ImportError as e:
        raise ImportError(SDK_MISSING) from e
    return anyio, mcp_types, Server, MCPError


def _linkelf_version() -> str:
    try:
        return version("linkelf")
    except PackageNotFoundError:
        return ""


def build_server(workspace: Workspace, settings=None):
    """The MCP server of ``workspace``: the tools, the resources, the prompts and the instructions on the SDK's low-level server.

    Parameters
    ----------
    workspace : Workspace
        Where handles are kept and which folders may be read.
    settings : QueueSettings, optional
        The job queue's memory budget, cost gate, worker count and results' cap (:class:`~linkelf.mcp_server.jobs.QueueSettings`);
        default its defaults. The queue starts with the server and is the workspace's in this process.

    Returns
    -------
    mcp.server.lowlevel.Server
        Not yet serving: :func:`run_stdio` serves it, and the SDK's ``mcp.Client(server)`` connects to it in process.

    Raises
    ------
    ImportError
        The SDK is not installed (:data:`SDK_MISSING`).
    """
    anyio, T, Server, MCPError = _sdk()
    import base64

    from jsonschema import Draft202012Validator

    from linkelf.mcp_server.jobs import queue_for
    from linkelf.mcp_server.library import ToolError
    from linkelf.mcp_server.store import StoreError
    from linkelf.mcp_server.resources import INSTRUCTIONS, RESOURCE_TEMPLATES, list_resources, read_resource
    from linkelf.mcp_server.prompts import PROMPTS, get_prompt
    from linkelf.mcp_server.tools import TOOLS, call_tool

    queue_for(workspace, settings)

    listed = [T.Tool(name=t.name, title=t.title, description=t.description, input_schema=t.input_schema,
                     output_schema=t.output_schema, annotations=T.ToolAnnotations(**_snake(t.annotations()))) for t in TOOLS]
    validators = {t.name: Draft202012Validator(t.input_schema) for t in TOOLS}

    def error(text: str):
        return T.CallToolResult(content=[T.TextContent(text=text)], is_error=True)

    async def on_list_tools(ctx, params):
        return T.ListToolsResult(tools=listed)

    async def on_call_tool(ctx, params):
        name, args = params.name, dict(params.arguments or {})
        if name not in validators:
            return error(f"no tool {name!r}; the tools are {[t.name for t in TOOLS]}")
        problems = sorted(validators[name].iter_errors(args), key=lambda e: list(e.absolute_path))
        if problems:
            first = problems[0]
            where = "/".join(str(p) for p in first.absolute_path) or "the arguments"
            return error(f"{name}: {where}: {first.message} (the tool's input schema)")
        try:
            result = await anyio.to_thread.run_sync(call_tool, workspace, name, args)
        except ToolError as e:
            return error(f"{name}: {e}")
        except Exception as e:                    # noqa: BLE001  the server is the user's own: say what failed
            return error(f"{name} failed: {type(e).__name__}: {e}")
        images = [T.ImageContent(data=base64.b64encode(data).decode("ascii"), mime_type=mime) for data, mime in result.images]
        return T.CallToolResult(content=[T.TextContent(text=result.text), *images], structured_content=result.structured)

    async def on_list_resources(ctx, params):
        return T.ListResourcesResult(resources=[T.Resource(name=r["name"], title=r["title"], uri=r["uri"], mime_type=r["mimeType"])
                                                for r in list_resources()])

    async def on_list_resource_templates(ctx, params):
        return T.ListResourceTemplatesResult(resource_templates=[
            T.ResourceTemplate(name=r["name"], title=r["title"], uri_template=r["uriTemplate"], description=r["description"],
                               mime_type=r["mimeType"]) for r in RESOURCE_TEMPLATES])

    async def on_read_resource(ctx, params):
        uri = str(params.uri)
        def read():
            with workspace.guard():
                return read_resource(workspace, uri)

        try:
            contents = await anyio.to_thread.run_sync(read)
        except (ToolError, StoreError) as e:
            raise MCPError(T.INVALID_PARAMS, str(e)) from None
        return T.ReadResourceResult(contents=[
            T.BlobResourceContents(uri=c["uri"], mime_type=c["mimeType"], blob=c["blob"]) if "blob" in c else
            T.TextResourceContents(uri=c["uri"], mime_type=c["mimeType"], text=c["text"]) for c in contents])

    async def on_list_prompts(ctx, params):
        return T.ListPromptsResult(prompts=[
            T.Prompt(name=p.name, title=p.title, description=p.description,
                     arguments=[T.PromptArgument(name=n, description=d, required=r) for n, d, r in p.arguments]) for p in PROMPTS])

    async def on_get_prompt(ctx, params):
        try:
            spec, text = get_prompt(params.name, dict(params.arguments or {}))
        except ToolError as e:
            raise MCPError(T.INVALID_PARAMS, str(e)) from None
        return T.GetPromptResult(description=spec.description, messages=[T.PromptMessage(role="user", content=T.TextContent(text=text))])

    server = Server(SERVER_NAME, version=_linkelf_version(), title="LinkElf", instructions=INSTRUCTIONS,
                    description="Simulated high-speed links of IEEE 802.3: profiles, blocks, channels and links, kept as handles",
                    on_list_tools=on_list_tools, on_call_tool=on_call_tool, on_list_resources=on_list_resources,
                    on_list_resource_templates=on_list_resource_templates, on_read_resource=on_read_resource,
                    on_list_prompts=on_list_prompts, on_get_prompt=on_get_prompt)
    server.middleware[:] = [m for m in server.middleware if type(m).__name__ != "OpenTelemetryMiddleware"]
    return server


def _snake(annotations: dict) -> dict:
    keys = {"title": "title", "readOnlyHint": "read_only_hint", "destructiveHint": "destructive_hint",
            "idempotentHint": "idempotent_hint", "openWorldHint": "open_world_hint"}
    return {keys[k]: v for k, v in annotations.items()}


def run_stdio(workspace: Workspace, settings=None) -> None:
    """Serve :func:`build_server` over this process's stdin and stdout until the client closes them; then stop the jobs still
    running or queued, which are marked failed with the reason (:meth:`JobQueue.shutdown <linkelf.mcp_server.jobs.JobQueue.shutdown>`).

    Raises
    ------
    ImportError
        The SDK is not installed (:data:`SDK_MISSING`).
    """
    anyio, _, _, _ = _sdk()
    from mcp.server.stdio import stdio_server

    from linkelf.mcp_server.jobs import queue_for

    server = build_server(workspace, settings)
    queue = queue_for(workspace)

    async def serve():
        async with stdio_server() as (read, write):
            await server.run(read, write, server.create_initialization_options())

    try:
        anyio.run(serve)
    finally:
        queue.shutdown("the server stopped (its client closed it)")
