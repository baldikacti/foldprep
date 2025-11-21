import os


class OutputGenerator:
    file_type = None

    def generate_from_single(self, data):
        """
        Generate output files when no bait column provided.
        Requires: self.outdir, self.create_output(), and self.file_type to be defined

        Args:
            data: List of dictionaries containing entry information
            output_dir: Directory to save the files
        """
        if self.file_type is None:
            raise NotImplementedError("Subclass must define 'file_type' attribute")
        # Create output directory if it doesn't exist
        os.makedirs(self.outdir, exist_ok=True)

        print(f"Generating {len(data)} {self.file_type.upper()} files...\n")

        # Generate all combinations
        file_count = 0
        for entry in data:
            entry_name = entry["entry"].replace(":", "_").replace(".", "_")
            filename = os.path.join(self.outdir, f"{entry_name}.{self.file_type}")
            self.create_output(entry, output_filename=filename)
            file_count += 1

        print(
            f"\n✓ Successfully generated {file_count} {self.file_type.upper()} files in '{self.outdir}/' directory"
        )

    def generate_all_combinations(self, data):
        """
        Generate output files for all bait-target combinations.
        Requires: self.outdir, self.create_output(), and self.file_type to be defined

        Args:
            data: List of dictionaries containing entry information
            output_dir: Directory to save the files
        """
        # Create output directory if it doesn't exist
        os.makedirs(self.outdir, exist_ok=True)

        # Find bait and non-bait entries
        bait_entries = [entry for entry in data if entry["bait"] == "1"]
        target_entries = [entry for entry in data if entry["bait"] == "0"]

        print(
            f"Found {len(bait_entries)} bait entry(ies) and {len(target_entries)} target entries"
        )
        print(
            f"Generating {len(bait_entries) * len(target_entries)} {self.file_type.upper()} files...\n"
        )

        # Generate all combinations
        file_count = 0
        for bait in bait_entries:
            for target in target_entries:
                # Create a descriptive filename
                bait_name = bait["entry"].replace(":", "_").replace(".", "_")
                target_name = target["entry"].replace(":", "_").replace(".", "_")
                filename = os.path.join(
                    self.outdir, f"{bait_name}_vs_{target_name}.{self.file_type}"
                )

                self.create_output(bait, target, output_filename=filename)
                file_count += 1

        print(
            f"\n✓ Successfully generated {file_count} {self.file_type.upper()} files in '{self.outdir}/' directory"
        )
