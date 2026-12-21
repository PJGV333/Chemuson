from __future__ import annotations

import json
import socket
import urllib.error
from dataclasses import dataclass

import pytest

from chemuson.chemio.rdkit_io import smiles_to_molgraph
from chemuson.chemio.rdkit_safe import smiles_to_molgraph_isolated
from chemuson.core.model import MolGraph
from chemuson.molecular_assistant import (
    MolecularAssistant,
    MolecularAssistantRequest,
    MolecularAssistantStatus,
    MolecularTransformationRequest,
    OPENAI_COMPATIBLE_PROFILES,
    OpenAICompatibleConfig,
    OpenAICompatibleProvider,
    get_openai_compatible_profile,
    ProviderCancelled,
    ProviderError,
    ProviderErrorCode,
    ProviderResponse,
)
from chemuson.molecular_assistant import provider as provider_module
from chemuson.molecular_assistant import service as service_module
from chemuson.molecular_assistant.limits import (
    CHEMIO_VALIDATION_TIMEOUT_S,
    MAX_HTTP_RESPONSE_BYTES,
    MAX_MODEL_CONTENT_BYTES,
    MAX_PROMPT_BYTES,
)


@dataclass
class FakeProvider:
    content: str = '{"smiles":"CCO"}'
    provider_id: str = "test-provider"
    model_id: str | None = "test-model"
    failure: Exception | None = None

    def __post_init__(self):
        self.calls: list[MolecularAssistantRequest] = []

    def generate(self, request: MolecularAssistantRequest) -> ProviderResponse:
        self.calls.append(request)
        if self.failure is not None:
            raise self.failure
        return ProviderResponse(content=self.content, model_id=self.model_id)


class SequenceProvider:
    provider_id = "sequence-provider"
    model_id = "sequence-model"

    def __init__(self, contents: list[str]) -> None:
        self.contents = list(contents)
        self.calls: list[MolecularAssistantRequest] = []

    def generate(self, request: MolecularAssistantRequest) -> ProviderResponse:
        self.calls.append(request)
        assert self.contents, "unexpected extra provider request"
        return ProviderResponse(self.contents.pop(0), self.model_id)


@dataclass
class FakeTransport:
    response: provider_module.HttpResponse | None = None
    failure: Exception | None = None
    responses: list[provider_module.HttpResponse | Exception] | None = None

    def __post_init__(self):
        self.calls: list[dict[str, object]] = []

    def post(self, url, *, headers, body, timeout_s, max_response_bytes):
        self.calls.append(
            {
                "url": url,
                "headers": dict(headers),
                "body": body,
                "timeout_s": timeout_s,
                "max_response_bytes": max_response_bytes,
            }
        )
        if self.failure is not None:
            raise self.failure
        if self.responses is not None:
            assert self.responses, "unexpected extra provider request"
            response = self.responses.pop(0)
            if isinstance(response, Exception):
                raise response
            return response
        assert self.response is not None
        return self.response


def _openai_body(
    content: str,
    *,
    model: str = "served-model",
    reasoning: str | None = None,
) -> bytes:
    message = {"content": content}
    if reasoning is not None:
        message["reasoning_content"] = reasoning
    return json.dumps(
        {"choices": [{"message": message}], "model": model}
    ).encode("utf-8")


def _single_atom_graph() -> MolGraph:
    graph = MolGraph()
    graph.add_atom("C", 0.0, 0.0)
    return graph


def _graph_chemistry_signature(graph: MolGraph):
    atoms = tuple(
        sorted(
            (
                atom.id,
                atom.element,
                atom.formal_charge,
                atom.isotope,
                atom.radical_electrons,
                atom.stereo_cip,
            )
            for atom in graph.atoms.values()
        )
    )
    bonds = tuple(
        sorted(
            (
                bond.a1_id,
                bond.a2_id,
                bond.order,
                bond.is_aromatic,
                bond.stereo.value,
                bond.stereo_ez,
            )
            for bond in graph.bonds.values()
        )
    )
    return atoms, bonds


def test_valid_fake_provider_uses_isolated_chemio_and_matches_standard_importer():
    parsed_graph, error = smiles_to_molgraph_isolated("CCO")
    if parsed_graph is None:
        pytest.skip(f"ChemIO RDKit worker unavailable: {error}")
    provider = FakeProvider()

    result = MolecularAssistant(provider).generate(
        MolecularAssistantRequest("Draw ethanol")
    )

    assert result.status is MolecularAssistantStatus.SUCCESS
    assert result.graph is not None and result.graph.atoms
    assert result.validation_passed is True
    assert result.reason_code is None
    assert result.proposed_smiles == "CCO"
    assert result.provider_id == "test-provider"
    assert result.model_id == "test-model"
    assert len(provider.calls) == 1
    assert _graph_chemistry_signature(result.graph) == _graph_chemistry_signature(
        smiles_to_molgraph("CCO")
    )


def test_real_invalid_smiles_is_rejected_by_isolated_chemio_when_available():
    _graph, error = smiles_to_molgraph_isolated("this is not a SMILES")
    if error == "rdkit_unavailable":
        pytest.skip("ChemIO RDKit worker unavailable")

    result = MolecularAssistant(FakeProvider(content='{"smiles":"this is not a SMILES"}')).generate(
        MolecularAssistantRequest("invalid structure")
    )

    assert result.status is MolecularAssistantStatus.INVALID_STRUCTURE
    assert result.reason_code == "invalid_smiles"
    assert result.graph is None
    assert result.validation_passed is False


def test_parser_receives_exact_smiles_and_configured_isolated_timeout(monkeypatch):
    provider = FakeProvider(content='{"smiles":" CCO "}')
    observed = {}
    graph = MolGraph()
    graph.add_atom("C", 0.0, 0.0)

    def fake_parser(smiles, *, timeout_s):
        observed["smiles"] = smiles
        observed["timeout_s"] = timeout_s
        return graph, None

    monkeypatch.setattr(service_module, "smiles_to_molgraph_isolated", fake_parser)
    result = MolecularAssistant(provider).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.SUCCESS
    assert result.proposed_smiles == " CCO "
    assert observed == {"smiles": " CCO ", "timeout_s": CHEMIO_VALIDATION_TIMEOUT_S}


@pytest.mark.parametrize(
    ("parser_error", "status", "reason", "validation_passed"),
    [
        ("invalid_input", MolecularAssistantStatus.INVALID_STRUCTURE, "invalid_smiles", False),
        ("timeout", MolecularAssistantStatus.VALIDATION_ERROR, "parser_timeout", None),
        ("rdkit_unavailable", MolecularAssistantStatus.VALIDATION_ERROR, "parser_unavailable", None),
        ("invalid_worker_json", MolecularAssistantStatus.VALIDATION_ERROR, "parser_error", None),
        ("worker_exit_code:2", MolecularAssistantStatus.VALIDATION_ERROR, "parser_error", None),
        ("parser exception says invalid_input", MolecularAssistantStatus.VALIDATION_ERROR, "parser_error", None),
        ("unexpected worker detail", MolecularAssistantStatus.VALIDATION_ERROR, "parser_error", None),
    ],
)
def test_chemio_error_identifiers_map_exactly_and_fail_closed(
    monkeypatch, parser_error, status, reason, validation_passed
):
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda _smiles, *, timeout_s: (None, parser_error),
    )
    result = MolecularAssistant(FakeProvider()).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is status
    assert result.reason_code == reason
    assert result.validation_passed is validation_passed
    assert result.proposed_smiles == "CCO"
    assert result.graph is None


def test_fake_provider_response_parsing_is_deterministic(monkeypatch):
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda _smiles, *, timeout_s: (_single_atom_graph(), None),
    )
    provider = FakeProvider()
    assistant = MolecularAssistant(provider)

    first = assistant.generate(MolecularAssistantRequest("ethanol"))
    second = assistant.generate(MolecularAssistantRequest("ethanol"))

    assert first.status is second.status is MolecularAssistantStatus.SUCCESS
    assert first.reason_code == second.reason_code is None
    assert first.proposed_smiles == second.proposed_smiles == "CCO"
    assert _graph_chemistry_signature(first.graph) == _graph_chemistry_signature(second.graph)
    assert len(provider.calls) == 2


def test_missing_or_unknown_parser_error_is_generic(monkeypatch):
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda _smiles, *, timeout_s: (None, None),
    )
    result = MolecularAssistant(FakeProvider()).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.VALIDATION_ERROR
    assert result.reason_code == "parser_error"
    assert result.graph is None
    assert result.validation_passed is None


def test_parser_exception_text_is_not_exposed(monkeypatch):
    def broken_parser(_smiles, *, timeout_s):
        raise RuntimeError("invalid_input: secret parser diagnostic")

    monkeypatch.setattr(service_module, "smiles_to_molgraph_isolated", broken_parser)
    result = MolecularAssistant(FakeProvider()).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.VALIDATION_ERROR
    assert result.reason_code == "parser_error"
    assert result.proposed_smiles == "CCO"
    assert result.graph is None


@pytest.mark.parametrize(
    ("content", "reason"),
    [
        ("", "invalid_json"),
        ("not json", "invalid_json"),
        ('{"smiles":"CCO"', "invalid_json"),
        ('{"smiles":"CCO","name":"ethanol"}', "unexpected_fields"),
        ('{"name":"ethanol"}', "missing_smiles"),
        ('{"smiles":"   "}', "empty_smiles"),
        ('{"smiles":4}', "invalid_json"),
        ('["CCO"]', "invalid_json"),
        ('```json\n{"smiles":"CCO"}\n```', "invalid_json"),
        ('prefix {"smiles":"CCO"}', "invalid_json"),
        ('{"smiles":"CCO"} suffix', "invalid_json"),
        ('{"smiles":"CCO","smiles":"CC"}', "invalid_json"),
        ('{"smiles":NaN}', "invalid_json"),
    ],
)
def test_response_decoder_rejects_non_contract_content_without_chemio(
    monkeypatch, content, reason
):
    def parser_must_not_run(*_args, **_kwargs):
        pytest.fail("ChemIO must not receive malformed model output")

    monkeypatch.setattr(service_module, "smiles_to_molgraph_isolated", parser_must_not_run)
    result = MolecularAssistant(FakeProvider(content=content)).generate(
        MolecularAssistantRequest("ethanol")
    )

    assert result.status is MolecularAssistantStatus.MALFORMED_RESPONSE
    assert result.reason_code == reason
    assert result.graph is None
    assert result.validation_passed is None


def test_model_content_limit_is_checked_before_json_parsing(monkeypatch):
    content = '{"smiles":"' + ("C" * MAX_MODEL_CONTENT_BYTES) + '"}'
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda *_args, **_kwargs: pytest.fail("oversized response must not reach ChemIO"),
    )
    result = MolecularAssistant(FakeProvider(content=content)).generate(
        MolecularAssistantRequest("ethanol")
    )
    assert result.status is MolecularAssistantStatus.MALFORMED_RESPONSE
    assert result.reason_code == "response_too_large"
    assert result.graph is None


@pytest.mark.parametrize(
    ("description", "reason"),
    [(" \n\t", "empty_prompt"), ("x" * (MAX_PROMPT_BYTES + 1), "request_too_large")],
    # IDs explícitos: el identificador automático de pytest depende de la
    # versión (escapa espacios de otra forma) y rompería el manifiesto CI.
    ids=["empty_prompt", "request_too_large"],
)
def test_invalid_prompt_is_rejected_before_provider_call(description, reason):
    provider = FakeProvider()

    result = MolecularAssistant(provider).generate(MolecularAssistantRequest(description))

    assert result.status is MolecularAssistantStatus.INVALID_REQUEST
    assert result.reason_code == reason
    assert result.graph is None
    assert provider.calls == []


def test_wrong_request_type_and_invalid_unicode_are_controlled():
    provider = FakeProvider()
    assistant = MolecularAssistant(provider)

    wrong_type = assistant.generate("draw ethanol")  # type: ignore[arg-type]
    invalid_unicode = assistant.generate(MolecularAssistantRequest("\ud800"))

    assert wrong_type.status is MolecularAssistantStatus.INVALID_REQUEST
    assert wrong_type.reason_code == "invalid_prompt"
    assert invalid_unicode.status is MolecularAssistantStatus.INVALID_REQUEST
    assert invalid_unicode.reason_code == "invalid_prompt"
    assert provider.calls == []


@pytest.mark.parametrize(
    ("failure", "reason"),
    [
        (ProviderError(ProviderErrorCode.TIMEOUT), "timeout"),
        (ProviderError(ProviderErrorCode.NETWORK_ERROR), "network_error"),
        (ProviderError(ProviderErrorCode.HTTP_ERROR), "http_error"),
        (ProviderError(ProviderErrorCode.PROVIDER_ERROR), "provider_error"),
        (RuntimeError("secret transport diagnostic"), "provider_error"),
    ],
)
def test_provider_failures_are_sanitized(failure, reason):
    result = MolecularAssistant(FakeProvider(failure=failure)).generate(
        MolecularAssistantRequest("ethanol")
    )

    assert result.status is MolecularAssistantStatus.PROVIDER_ERROR
    assert result.reason_code == reason
    assert result.graph is None
    assert result.validation_passed is None
    assert "secret" not in repr(result)


def test_explicit_cancellation_returns_no_partial_graph():
    result = MolecularAssistant(FakeProvider(failure=ProviderCancelled())).generate(
        MolecularAssistantRequest("ethanol")
    )

    assert result.status is MolecularAssistantStatus.CANCELLED
    assert result.reason_code == "cancelled"
    assert result.graph is None
    assert result.validation_passed is None


def test_transform_uses_typed_request_and_existing_decoder_validation(monkeypatch):
    provider = FakeProvider(content='{"smiles":"CCO"}')
    parser_calls = []
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda smiles, *, timeout_s: parser_calls.append((smiles, timeout_s))
        or (_single_atom_graph(), None),
    )

    result = MolecularAssistant(provider).transform(
        MolecularTransformationRequest("OCC", "Replace terminal oxygen with chlorine")
    )

    assert result.status is MolecularAssistantStatus.SUCCESS
    assert parser_calls == [("CCO", CHEMIO_VALIDATION_TIMEOUT_S)]
    assert len(provider.calls) == 1
    assert "Source SMILES: OCC" in provider.calls[0].description
    assert "Replace terminal oxygen with chlorine" in provider.calls[0].description


def test_transform_rejects_missing_source_or_instruction_without_provider_io():
    provider = FakeProvider()
    result = MolecularAssistant(provider).transform(
        MolecularTransformationRequest(" ", "change the molecule")
    )
    assert result.status is MolecularAssistantStatus.INVALID_REQUEST
    assert result.reason_code == "invalid_transformation"
    assert provider.calls == []


def test_fake_provider_path_does_not_open_network(monkeypatch):

    def network_must_not_open(*_args, **_kwargs):
        pytest.fail("fake-provider tests must not open a network connection")

    monkeypatch.setattr(provider_module.urllib.request, "build_opener", network_must_not_open)
    monkeypatch.setattr(
        service_module,
        "smiles_to_molgraph_isolated",
        lambda _smiles, *, timeout_s: (_single_atom_graph(), None),
    )
    result = MolecularAssistant(FakeProvider()).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.SUCCESS


def test_openai_adapter_posts_explicit_request_and_extracts_transport_metadata():
    transport = FakeTransport(
        response=provider_module.HttpResponse(200, _openai_body('{"smiles":"CCO"}'))
    )
    config = OpenAICompatibleConfig(
        base_url="https://provider.example/v1/",
        model="configured-model",
        api_key="test-secret",
        timeout_s=12.5,
        supports_json_output=True,
        provider_id="test-gateway",
    )
    provider = OpenAICompatibleProvider(config, transport=transport)

    response = provider.generate(MolecularAssistantRequest("Draw ethanol"))

    call = transport.calls[0]
    payload = json.loads(call["body"])
    assert call["url"] == "https://provider.example/v1/chat/completions"
    assert call["headers"]["Authorization"] == "Bearer test-secret"
    assert call["headers"]["Content-Type"] == "application/json"
    assert call["timeout_s"] == 12.5
    assert call["max_response_bytes"] == MAX_HTTP_RESPONSE_BYTES
    assert payload["model"] == "configured-model"
    assert payload["stream"] is False
    assert payload["max_tokens"] == config.max_tokens
    assert payload["response_format"] == {"type": "json_object"}
    assert payload["messages"][1] == {"role": "user", "content": "Draw ethanol"}
    assert response == ProviderResponse(
        '{"smiles":"CCO"}',
        "served-model",
        structured_output_requested=True,
        structured_output_native=True,
    )
    assert provider.provider_id == "test-gateway"
    assert provider.model_id == "configured-model"
    assert "test-secret" not in repr(config)


@pytest.mark.parametrize(
    ("profile_id", "expected_url", "api_key"),
    [
        ("openai", "https://api.openai.com/v1/chat/completions", "test-key"),
        ("lm-studio", "http://127.0.0.1:1234/v1/chat/completions", None),
        ("llama-cpp", "http://127.0.0.1:8080/v1/chat/completions", None),
    ],
)
def test_provider_profiles_use_the_same_explicit_chat_completions_contract(
    profile_id, expected_url, api_key
):
    profile = get_openai_compatible_profile(profile_id)
    assert profile is not None
    transport = FakeTransport(
        response=provider_module.HttpResponse(200, _openai_body('{"smiles":"CCO"}'))
    )
    provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig(
            base_url=profile.default_base_url,
            model="endpoint-owned-model-id",
            api_key=api_key,
            provider_id=profile.profile_id,
        ),
        transport=transport,
    )

    response = provider.generate(MolecularAssistantRequest("Draw ethanol"))

    request = transport.calls[0]
    assert request["url"] == expected_url
    assert json.loads(request["body"])["model"] == "endpoint-owned-model-id"
    assert ("Authorization" in request["headers"]) is (api_key is not None)
    assert provider.provider_id == profile_id
    assert response.model_id == "served-model"


def test_provider_profile_catalog_is_explicit_unique_and_keeps_generic_default():
    profile_ids = [profile.profile_id for profile in OPENAI_COMPATIBLE_PROFILES]
    assert profile_ids == ["openai-compatible", "openai", "lm-studio", "llama-cpp"]
    assert len(profile_ids) == len(set(profile_ids))
    assert get_openai_compatible_profile("openai").api_key_required is True
    assert get_openai_compatible_profile("lm-studio").api_key_required is False
    assert get_openai_compatible_profile("llama-cpp").api_key_required is False
    assert get_openai_compatible_profile("not-configured") is None
    assert OpenAICompatibleConfig("https://provider.example/v1", "model").provider_id == "openai-compatible"


def test_openai_adapter_omits_json_mode_for_prompt_only_capability():
    transport = FakeTransport(
        response=provider_module.HttpResponse(200, _openai_body('{"smiles":"CCO"}'))
    )
    provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig(
            "http://localhost:8000",
            "local-model",
            supports_json_output=False,
        ),
        transport=transport,
    )

    provider.generate(MolecularAssistantRequest("Draw ethanol"))

    payload = json.loads(transport.calls[0]["body"])
    assert "response_format" not in payload
    assert "Authorization" not in transport.calls[0]["headers"]


@pytest.mark.parametrize(
    ("failure", "reason"),
    [
        (TimeoutError("secret"), "timeout"),
        (socket.timeout("secret"), "timeout"),
        (OSError("secret"), "network_error"),
        (urllib.error.URLError("secret"), "network_error"),
        (urllib.error.URLError(TimeoutError("secret")), "timeout"),
    ],
)
def test_http_transport_errors_map_to_stable_codes(failure, reason):
    provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig("https://provider.example", "model"),
        transport=FakeTransport(failure=failure),
    )
    result = MolecularAssistant(provider).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.PROVIDER_ERROR
    assert result.reason_code == reason
    assert result.graph is None
    assert "secret" not in repr(result)


def test_http_status_and_invalid_provider_envelope_are_controlled():
    http_error_provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig("https://provider.example", "model"),
        transport=FakeTransport(response=provider_module.HttpResponse(429, b"secret")),
    )
    protocol_error_provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig("https://provider.example", "model"),
        transport=FakeTransport(response=provider_module.HttpResponse(200, b"{}")),
    )

    http_result = MolecularAssistant(http_error_provider).generate(
        MolecularAssistantRequest("ethanol")
    )
    protocol_result = MolecularAssistant(protocol_error_provider).generate(
        MolecularAssistantRequest("ethanol")
    )

    assert http_result.status is MolecularAssistantStatus.PROVIDER_ERROR
    assert http_result.reason_code == "http_error"
    assert protocol_result.status is MolecularAssistantStatus.PROVIDER_ERROR
    assert protocol_result.reason_code == "provider_error"
    assert "secret" not in repr(http_result)


def test_oversized_http_body_maps_to_malformed_response():
    provider = OpenAICompatibleProvider(
        OpenAICompatibleConfig("https://provider.example", "model"),
        transport=FakeTransport(
            response=provider_module.HttpResponse(
                200,
                b" " * (MAX_HTTP_RESPONSE_BYTES + 1),
            )
        ),
    )
    result = MolecularAssistant(provider).generate(MolecularAssistantRequest("ethanol"))

    assert result.status is MolecularAssistantStatus.MALFORMED_RESPONSE
    assert result.reason_code == "response_too_large"
    assert result.graph is None


def test_real_urllib_transport_reads_at_most_limit_plus_one(monkeypatch):
    class FakeResponse:
        status = 200

        def __init__(self):
            self.requested_read_size = None

        def __enter__(self):
            return self

        def __exit__(self, *_args):
            return None

        def read(self, size):
            self.requested_read_size = size
            return b"x" * size

    class FakeOpener:
        def __init__(self, response):
            self.response = response

        def open(self, _request, *, timeout):
            assert timeout == 1.0
            return self.response

    response = FakeResponse()
    monkeypatch.setattr(
        provider_module.urllib.request,
        "build_opener",
        lambda *_handlers: FakeOpener(response),
    )
    with pytest.raises(ProviderError) as error:
        provider_module._UrllibTransport().post(
            "https://provider.example/v1/chat/completions",
            headers={},
            body=b"{}",
            timeout_s=1.0,
            max_response_bytes=10,
        )

    assert error.value.code is ProviderErrorCode.RESPONSE_TOO_LARGE
    assert response.requested_read_size == 11


def test_redirect_handler_does_not_follow_server_selected_destination():
    handler = provider_module._NoRedirectHandler()
    assert handler.redirect_request(None, None, 302, "Found", {}, "http://elsewhere/") is None


@pytest.mark.parametrize(
    "config_kwargs",
    [
        {"base_url": "", "model": "model"},
        {"base_url": "file:///tmp/model", "model": "model"},
        {"base_url": "https://user:pass@provider.example", "model": "model"},
        {"base_url": "https://provider.example?token=secret", "model": "model"},
        {"base_url": " https://provider.example", "model": "model"},
        {"base_url": "https://provider.example", "model": " "},
        {"base_url": "https://provider.example", "model": " model"},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": 0},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": 9},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": 601},
        {"base_url": "https://provider.example", "model": "model", "max_tokens": 63},
        {"base_url": "https://provider.example", "model": "model", "max_tokens": 8193},
        {"base_url": "https://provider.example", "model": "model", "max_tokens": True},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": True},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": float("inf")},
        {"base_url": "https://provider.example", "model": "model", "timeout_s": 10**1000},
    ],
)
def test_provider_configuration_requires_explicit_safe_endpoint_and_finite_timeout(
    config_kwargs,
):
    with pytest.raises(ValueError):
        OpenAICompatibleConfig(**config_kwargs)


@pytest.mark.parametrize("api_key", ["first\nsecond", "first\rsecond", "first\r\nsecond"])
def test_api_key_rejects_actual_line_break_characters(api_key):
    with pytest.raises(ValueError, match="api_key"):
        OpenAICompatibleConfig("https://provider.example", "model", api_key=api_key)


@pytest.mark.parametrize("api_key", ["first\\nsecond", "first\\rsecond"])
def test_api_key_allows_literal_backslash_sequences(api_key):
    config = OpenAICompatibleConfig("https://provider.example", "model", api_key=api_key)
    assert config.api_key == api_key


@pytest.mark.parametrize(
    "base_url",
    [
        "https://provider.example/v1",
        "https://api.openai.com/v1",
        "http://localhost:8080/v1",
        "http://127.0.0.1:8081/v1",
        "http://127.23.45.67/v1",
        "http://[::1]:8080/v1",
    ],
)
def test_api_keys_are_allowed_only_over_tls_or_loopback_http(base_url):
    config = OpenAICompatibleConfig(base_url, "model", api_key="confidential-key")

    assert config.api_key == "confidential-key"
    assert "confidential-key" not in repr(config)


@pytest.mark.parametrize(
    "base_url",
    [
        "http://example.com/v1",
        "http://192.168.1.12:8080/v1",
        "http://10.2.3.4/v1",
        "http://172.20.1.7/v1",
        "http://[2001:db8::1]/v1",
    ],
)
def test_api_key_is_rejected_for_all_non_loopback_http_hosts(base_url):
    with pytest.raises(ValueError, match="HTTPS or a loopback") as error:
        OpenAICompatibleConfig(base_url, "model", api_key="confidential-key")

    assert "confidential-key" not in str(error.value)


def test_unkeyed_remote_http_remains_valid():
    config = OpenAICompatibleConfig("http://model-server.example/v1", "model")
    assert config.endpoint_url == "http://model-server.example/v1/chat/completions"
