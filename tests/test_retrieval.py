import importlib.util
import io
from pathlib import Path
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]


def load_script(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class RetrievalTests(unittest.TestCase):
    def test_batch_mapping_and_unmatched(self):
        module = load_script("mapping", "UniProt transformer.py")
        with patch.object(module.requests, "post") as post:
            post.return_value.json.return_value = [
                {"queryIndex": 1, "stringId": "9606.ENSP00000002"},
            ]
            self.assertEqual(module.uniprot_to_ensp(["A", "B", "A"]), {
                "A": None, "B": "ENSP00000002"
            })
            self.assertTrue(post.call_args.args[0].endswith("/api/json/get_string_ids"))
            self.assertEqual(post.call_args.kwargs["data"]["identifiers"], "A\rB")
            self.assertEqual(post.call_args.kwargs["data"]["species"], 9606)

    def test_network_filters_to_requested_panel(self):
        module = load_script("network", "Request  to the CVS.py")
        with patch.object(module.requests, "post") as post:
            post.return_value.text = (
                "stringId_A\tstringId_B\tpreferredName_A\tpreferredName_B\tscore\n"
                "9606.ENSP00000001\t9606.ENSP00000002\tA\tB\t0.95\n"
                "9606.ENSP00000001\t9606.ENSP00000003\tA\tC\t0.95\n"
            )
            output = io.StringIO()
            result = module.fetch_string_interactions(
                ["ENSP00000001", "ENSP00000002", "N/A"], output
            )
            self.assertEqual(len(result), 1)
            self.assertNotIn("ENSP00000003", output.getvalue())
            self.assertTrue(post.call_args.args[0].endswith("/api/tsv/network"))
            data = post.call_args.kwargs["data"]
            self.assertEqual(data["network_type"], "functional")
            self.assertEqual(data["identifiers"], "9606.ENSP00000001\r9606.ENSP00000002")
            self.assertEqual(data["required_score"], 900)


if __name__ == "__main__":
    unittest.main()
