def write_data(file_path, data):
    with open(file_path, "w") as f:
        f.write(str(data))