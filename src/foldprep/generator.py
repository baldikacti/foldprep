import os


class OutputGenerator:
    """Base class for generating output files from entry data."""

    file_type = None
    pool_mode = False

    def generate_from_single(self, data):
        """
        Generate output files when no bait column provided.
        Requires: self.outdir, self.create_output(), self.pool_mode, and self.file_type to be defined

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
        if self.pool_mode:
            result = self.partition_balanced(data, max_length=5000)
            for i, res in enumerate(result):
                filename = os.path.join(self.outdir, f"pool_{i + 1}.{self.file_type}")
                self.create_output(res, output_filename=filename)
                file_count += 1
        else:
            for entry in data:
                entry_name = entry["entry"].replace(":", "_").replace(".", "_")
                filename = os.path.join(self.outdir, f"{entry_name}.{self.file_type}")
                self.create_output([entry], output_filename=filename)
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
        if self.pool_mode:
            for bait in bait_entries:
                result = self.partition_balanced(
                    target_entries, bait=bait, max_length=5000
                )
                for i, res in enumerate(result):
                    bait_name = bait["entry"].replace(":", "_").replace(".", "_")
                    filename = os.path.join(
                        self.outdir, f"{bait_name}_pool_{i + 1}.{self.file_type}"
                    )
                    self.create_output(res, output_filename=filename)
                    file_count += 1
        else:
            for bait in bait_entries:
                for target in target_entries:
                    # Create a descriptive filename
                    bait_name = bait["entry"].replace(":", "_").replace(".", "_")
                    target_name = target["entry"].replace(":", "_").replace(".", "_")
                    filename = os.path.join(
                        self.outdir, f"{bait_name}_vs_{target_name}.{self.file_type}"
                    )

                    self.create_output([bait, target], output_filename=filename)
                    file_count += 1

        print(
            f"\n✓ Successfully generated {file_count} {self.file_type.upper()} files in '{self.outdir}/' directory"
        )

    def partition_balanced(self, items, bait=None, max_length=5000):
        """
        Partition a list of dicts with 'length' key into balanced groups.
        Each partition will contain all items from bait plus balanced items from the main list.

        Args:
            items: List of dicts, each with a 'length' key
            max_length: Maximum sum of lengths per group (default 5000)
            bait: Dict to include in every partition (default None)

        Returns:
            List of lists, where each sublist is a balanced partition containing bait items
        """
        if bait is None:
            bait = {}

        # Calculate total bait length
        bait_length = bait["length"]

        # Validate that bait fits within max_length
        if bait_length > max_length:
            raise ValueError(
                f"Bait length ({bait_length}) exceeds max_length ({max_length})"
            )

        # Adjusted max length for non-bait items
        adjusted_max_length = max_length - bait_length

        groups = []
        group_stats = []  # [(total_length, count), ...]

        for item in sorted(items, key=lambda x: x["length"], reverse=True):
            length = item["length"]

            # Find best fitting group (fewest items, can accommodate)
            valid = [
                (i, total, count)
                for i, (total, count) in enumerate(group_stats)
                if total + length <= adjusted_max_length
            ]

            if valid:
                idx = min(valid, key=lambda x: (x[2], -x[1]))[0]
                groups[idx].append(item)
                group_stats[idx] = (
                    group_stats[idx][0] + length,
                    group_stats[idx][1] + 1,
                )
            else:
                groups.append([item])
                group_stats.append((length, 1))

        # Add bait items to each group
        for group in groups:
            group.insert(0, bait)

        return groups
