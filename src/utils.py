# Get lr pkn from liana
#def get_lr:

def get_lr():
    import liana as li
    lr = li.resource.select_resource(
        resource_name='consensus'
        )
    lr.to_csv("data/pkn/lr.csv")
