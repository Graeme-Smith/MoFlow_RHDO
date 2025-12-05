from src.nipd_data_generator.cli import list_genes


def test_list_genes(capfd):
    list_genes()
    captured = capfd.readouterr()
    assert captured == 0
