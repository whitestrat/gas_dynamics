class Cross:
    """Конфигурация лагранжевой схемы «крест»."""
    type = "cross_test"

    @classmethod
    def open(cls, config):
        task = cls()
        task.mesh = config["mesh"]
        task.time = config["time"]
        task.modules = config["modules"]
        return task


Problem = Cross
